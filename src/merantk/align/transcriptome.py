"""Bisulfite read mapping to a transcriptome with Bowtie2 (formerly meRanT.pl).

Reads are C->T (forward / mate 1) or G->A (reverse / mate 2) converted and aligned to a C->T
converted transcriptome. Alignments to several transcripts are resolved with a transcript to gene
map: reads aligning equally well to transcripts of different genes (MG) or to several places of
the same transcript (MP) are ambiguous; for several transcripts of one gene the longest
transcript wins. The gene name is stored in the ``ZG`` tag.
"""

from __future__ import annotations

import glob
import logging
import os
import re
import shutil
import subprocess
from collections import Counter
from dataclasses import dataclass, field

from ..core import plots as P
from ..core.mbias import MBias
from ..core.seq import C2T_REF, convert_fasta
from . import samrec as S
from .engine import (
    AlignConfig,
    AlignError,
    BatchReader,
    BatchResult,
    OutputCollector,
    ReadFeeder,
    Report,
    apply_strandedness,
    check_tool,
    default_workers,
    finalize,
    finish_aligner,
    kill_aligners,
    log_read_filters,
    make_tmpdir,
    merge_streams,
    plot_alignment,
    qual_offset,
    record_metrics,
    report_bases,
    report_inputs,
    resolve_outputs,
    run_batches,
    start_aligner,
)

log = logging.getLogger("merantk.t")

SUPPORTED_BOWTIE2 = ("2.2.9", "2.4.5")


@dataclass
class TConfig(AlignConfig):
    bowtie2: str = "bowtie2"
    bowtie2_build: str = "bowtie2-build"
    index: str = ""
    id2gene: str = ""
    mode: str = "local"
    N: int = 0
    L: int = 20
    D: int = 30
    R: int = 2
    I: int = 0
    X: int = 1000
    min_score: str = ""
    k: int = 10
    all_alignments: bool = False
    gene_map: dict[str, tuple[str, int]] = field(default_factory=dict)


# --------------------------------------------------------------------------- index


def mkbsidx(fasta: str, idx_dir: str, threads: int = 1, bowtie2_build: str = "bowtie2-build") -> str:
    """C->T convert the transcript FASTA file(s) and build a Bowtie2 index."""
    check_tool(bowtie2_build, "bowtie2-build")
    files = []
    for part in fasta.split(","):
        hits = sorted(glob.glob(part))
        files.extend(hits if hits else [part])
    for f in files:
        if not os.access(f, os.R_OK):
            raise AlignError(f"Could not read: {f}")
    os.makedirs(idx_dir, exist_ok=True)
    conv = []
    for f in files:
        base, suf = os.path.splitext(os.path.basename(f))
        out = os.path.abspath(os.path.join(idx_dir, f"{base}_C2T{suf}"))
        print(f"BS converting reference: {f} -> {out}")
        convert_fasta(f, out, C2T_REF)
        conv.append(out)
    name = _index_name(conv, idx_dir)
    cmd = [bowtie2_build, "--threads", str(max(1, threads)), "-q", "-o", "3", "-f", ",".join(conv), name]
    print(f"Indexing ... it may take a while to create: {name}")
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0 or re.search(r"^Error:", r.stdout + r.stderr, re.M):
        raise AlignError(f"Could not generate the BS index:\n{r.stdout}{r.stderr}")
    print(f"\nFinished building the BS index for: {fasta}\nBS index is stored in: {idx_dir}\n"
          f"BS index name: {name}\nUse: '{name}' as '-x' option or assign it to the 'BS_BWT2IDX' "
          "environment variable in the 'align' runMode\n")
    return name


def _index_name(files: list[str], idx_dir: str) -> str:
    names = [os.path.splitext(os.path.basename(f))[0] for f in files]
    prefix = os.path.commonprefix(names)
    return os.path.join(os.path.abspath(idx_dir), prefix or "meRanT_C2T")


def read_gene_map(path: str) -> dict[str, tuple[str, int]]:
    m: dict[str, tuple[str, int]] = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 2 or not f[0]:
                continue
            try:
                ln = int(f[2]) if len(f) > 2 and f[2] else 0
            except ValueError:
                ln = 0
            m[f[0]] = (f[1], ln)
    return m


def write_id2gene(gtf: str, out: str, prefix: str = "", gene_attribute: str = "gene_id") -> tuple[int, int]:
    """Write the transcript -> gene map (id<TAB>gene<TAB>length) ``align()`` needs, from the GTF alone:
    no transcript FASTA is read, since both the gene and the spliced transcript length (used to break
    ties between several transcripts of one gene, see ``_gene``) come from the GTF's exon structure.
    Returns (transcripts written, genes seen). ``gene_attribute``: the GTF attribute used as the gene
    column, e.g. ``gene_id`` (default, a stable id) or ``gene_name`` (a display symbol)."""
    from ..annotate.classify import read_gene_model

    model = read_gene_model(gtf, prefix, name_attr=gene_attribute)
    n = 0
    with open(out, "w") as fh:
        for g in model.genes.values():
            for tr in g["transcripts"]:
                if tr.length:
                    fh.write(f"{tr.tid}\t{g['name']}\t{tr.length}\n")
                    n += 1
    return n, len(model.genes)


def bowtie2_version(cmd: str) -> str:
    r = subprocess.run([cmd, "--version"], capture_output=True, text=True)
    m = re.search(r"version\s+(\S+)", r.stdout)
    return m.group(1) if m else ""


# --------------------------------------------------------------------------- analysis


def _gene(cfg: TConfig, ref: str) -> tuple[str, int]:
    g = cfg.gene_map.get(ref)
    return g if g is not None else ("unknown", 0)


def _edit_ok(cfg: TConfig, f: list[str], stats: Counter) -> bool:
    nm = S.tag_int(f, "NM", 0) or 0
    if nm > cfg.max_edit_dist or nm / max(1, len(f[9])) > cfg.max_mm_rate:
        stats["editDistFilter"] += 1
        return False
    return True


def _flag_ok(flag: int) -> bool:
    if flag & 0x1:
        return (not flag & 0x10 and flag & 0x40 != 0) or (flag & 0x10 != 0 and flag & 0x80 != 0)
    return not flag & 0x10


def _add_zg(f: list[str], gene: str) -> list[str]:
    return f[:11] + [f"ZG:Z:{gene}"] + f[11:]


def _unal(res: BatchResult, u, mates=(0,)) -> None:
    for m in mates:
        res.unal.append((u.file_idx, m, u.recs[m].text()))


def analyse_batch(batch: list, cfg: TConfig) -> BatchResult:
    res = BatchResult()
    if cfg.mbias_plot:
        res.mbias = MBias(cfg.mbias_qs, cfg.qs_offset or 33)
    for u, per in batch:
        recs = per[0]
        if cfg.paired:
            _analyse_pe(u, recs, cfg, res)
        else:
            _analyse_se(u, recs, cfg, res)
    return res


def _orig(u, i: int = 0) -> str:
    return u.recs[i].seq.decode()


def _mb(res: BatchResult, u, f: list[str], mate: int, local: bool, clips=None) -> None:
    if res.mbias is None:
        return
    c = clips if clips is not None else S.clips_of(f, local)
    lc, rc = S.mbias_clips(f, c)
    res.mbias.add(u.recs[mate].seq, u.recs[mate].qual, lc, rc, mate)


def _analyse_se(u, recs: list[list[str]], cfg: TConfig, res: BatchResult) -> None:
    st = res.stats
    name = u.recs[0].name()
    mate = 1 if cfg.reverse_se else 0
    local = cfg.mode == "local"
    if not recs or int(recs[0][1]) & 0x4:
        st["bowtie2unal"] += 1
        st["u_unaligned"] += 1
        _unal(res, u)
        return
    if not S.has_tag(recs[0], "XS"):
        f = recs[0]
        if not _edit_ok(cfg, f, st):
            st["u_filtered"] += 1
            return
        f[0] = name
        S.restore_seq(f, _orig(u))
        gene, _ = _gene(cfg, f[2])
        f = _add_zg(f, gene)
        _mb(res, u, f, mate, local)
        res.sam_u.append(S.to_line(f))
        res.mapped_u.add(f[2])
        st["uniqGeneUniqTranscript"] += 1
        st["u_unique_tx"] += 1
        record_metrics(st, f)
        return
    # multi mappers
    best = None
    amb: list[tuple[str, list[str], list[str]]] = []  # (type, amb-report fields, sam fields)
    for f in recs:
        if not _edit_ok(cfg, f, st):
            continue
        f[0] = name
        S.restore_seq(f, _orig(u))
        gene, tlen = _gene(cfg, f[2])
        f = _add_zg(f, gene)
        a = {"gene": gene, "ref": f[2], "tlen": tlen, "AS": S.tag_int(f, "AS", -10**9), "f": f}
        if best is None or a["AS"] > best["AS"]:
            best = a
            amb = []
        elif a["gene"] != best["gene"] and a["AS"] == best["AS"]:
            amb.append(("MG", ["MG", name, f[2], gene, best["gene"]], f))
        elif a["ref"] == best["ref"] and a["AS"] == best["AS"]:
            amb.append(("MP", ["MP", name, f[2], f[3], best["f"][3], gene], f))
        elif a["tlen"] > best["tlen"] and a["AS"] >= best["AS"]:
            # same gene, longer transcript with the same score
            best = a
            amb = [x for x in amb if x[0] == "MG"]
    if best is None:
        st["u_filtered"] += 1
        return
    if amb:
        _report_amb(amb, cfg, res)
        st["mgMapperFilter"] += any(t == "MG" for t, _, _ in amb)
        st["mtpMapperFilter"] += any(t == "MP" for t, _, _ in amb)
        st["u_amb_gene" if any(t == "MG" for t, _, _ in amb) else "u_amb_pos"] += 1
        return
    f = best["f"]
    f[1] = str(int(f[1]) & ~0x100)
    _mb(res, u, f, mate, local)
    res.sam_u.append(S.to_line(f))
    res.mapped_u.add(f[2])
    st["uniqGeneMultiTranscript"] += 1
    st["u_unique_gene"] += 1
    record_metrics(st, f)


def _report_amb(amb, cfg: TConfig, res: BatchResult) -> None:
    for _, rep, f in amb:
        if cfg.report_ambiguous:
            res.amb.append("\t".join(rep) + "\n")
        if cfg.save_mm:
            res.sam_m.append(S.to_line(f))
            res.mapped_m.add(f[2])


def _sort_mates(pair: list[list[str]]) -> list[list[str]]:
    a, b = pair
    return [a, b] if int(a[1]) & 0x40 else [b, a]


def _filter_mates(mates: list, cfg: TConfig, st: Counter) -> list:
    out = list(mates)
    for i, m in enumerate(out):
        if m is not None and not _flag_ok(int(m[1])):
            st["flagFilter"] += 1
            out[i] = None
    for i, m in enumerate(out):
        if m is not None and not _edit_ok(cfg, m, st):
            out[i] = None
    return out


def _mk_se(f: list[str]) -> None:
    S.unpair(f)
    S.remove_tag(f, "YS")


def _write_pair(u, mates: list, cfg: TConfig, res: BatchResult, stat: str, primary: bool) -> None:
    local = cfg.mode == "local"
    clips = [S.clips_of(m, local) if m is not None else (0, 0) for m in mates]
    if cfg.fix_mate_overlap and mates[0] is not None and mates[1] is not None:
        if S.fix_overlap(mates[0], mates[1], clips[0], clips[1], cfg.hard_clip_mo):
            clips = [S.end_clips(m[5]) for m in mates]
    st = res.stats
    st["u_unique_tx" if stat == "uniqGeneUniqTranscript" else "u_unique_gene"] += 1
    st["u_pair_both" if mates[0] is not None and mates[1] is not None else "u_pair_single"] += 1
    for i, m in enumerate(mates):
        if m is None:
            continue
        if primary:
            m[1] = str(int(m[1]) & ~0x100)
        _mb(res, u, m, i, local, clips[i])
        res.sam_u.append(S.to_line(m))
        res.mapped_u.add(m[2])
        st[stat] += 1
        record_metrics(st, m)


def _analyse_pe(u, recs: list[list[str]], cfg: TConfig, res: BatchResult) -> None:
    st = res.stats
    name = u.recs[0].name()
    if not recs:
        st["bowtie2unal"] += 2
        st["u_unaligned"] += 1
        _unal(res, u, (0, 1))
        return
    pairs = [_sort_mates(recs[i:i + 2]) for i in range(0, len(recs) - 1, 2)]
    m0, m1 = pairs[0]
    if (int(m0[1]) | int(m1[1])) & 0xC:
        st["bowtie2unal"] += 2
        st["u_unaligned"] += 1
        _unal(res, u, (0, 1))
        return
    for p in pairs:
        for i, m in enumerate(p):
            m[0] = name
            S.restore_seq(m, _orig(u, i))
    if not (S.has_tag(m0, "XS") or S.has_tag(m1, "XS")):
        mates = _filter_mates([m0, m1], cfg, st)
        valid = [m for m in mates if m is not None]
        if not valid:
            st["u_filtered"] += 1
            return
        if len(valid) == 2 and m0[2] != m1[2]:
            log.debug("Mate pair aligns discordantly to different transcripts: %s", name)
            st["u_filtered"] += 1
            return
        if len(valid) == 1:
            _mk_se(valid[0])
        for m in valid:
            m[:] = _add_zg(m, _gene(cfg, m[2])[0])
        _write_pair(u, mates, cfg, res, "uniqGeneUniqTranscript", primary=False)
        return

    best = None
    amb: list = []
    for p in pairs:
        if p[0][2] != p[1][2]:
            continue  # discordant
        gene, tlen = _gene(cfg, p[0][2])
        p = [_add_zg(m, gene) for m in p]
        as_sum = sum(S.tag_int(m, "AS", 0) or 0 for m in p)
        mates = _filter_mates(p, cfg, st)
        valid = [m for m in mates if m is not None]
        if not valid:
            continue
        if len(valid) == 1:
            _mk_se(valid[0])
        a = {"gene": gene, "ref": p[0][2], "tlen": tlen, "AS": as_sum, "mates": mates}
        if best is None or a["AS"] > best["AS"]:
            best = a
            amb = []
        elif a["gene"] != best["gene"] and a["AS"] == best["AS"]:
            bpos = next(m for m in best["mates"] if m is not None)[3]
            amb.append(("MG", [["MG", name, m[2], gene, best["gene"]] if m is not None else None
                               for m in mates], mates, bpos))
        elif a["ref"] == best["ref"] and a["AS"] == best["AS"]:
            bpos = next(m for m in best["mates"] if m is not None)[3]
            amb.append(("MP", [["MP", name, m[2], m[3], bpos, gene] if m is not None else None
                               for m in mates], mates, bpos))
        elif a["tlen"] > best["tlen"] and a["AS"] >= best["AS"]:
            best = a
            amb = [x for x in amb if x[0] == "MG"]
    if best is None:
        st["u_filtered"] += 1
        return
    if amb:
        mg = mp_ = 0
        for typ, reps, mates, _ in amb:
            n = 0
            for rep, m in zip(reps, mates, strict=True):
                if m is None:
                    continue
                n += 1
                if cfg.report_ambiguous:
                    res.amb.append("\t".join(rep) + "\n")
                if cfg.save_mm:
                    res.sam_m.append(S.to_line(m))
                    res.mapped_m.add(m[2])
            if typ == "MG":
                mg = max(mg, n)
            else:
                mp_ = max(mp_, n)
        st["mgMapperFilter"] += mg
        if mg == 0:
            st["mtpMapperFilter"] += mp_
        st["u_amb_gene" if any(t == "MG" for t, *_ in amb) else "u_amb_pos"] += 1
        return
    _write_pair(u, best["mates"], cfg, res, "uniqGeneMultiTranscript", primary=True)


# --------------------------------------------------------------------------- driver


def bowtie2_command(cfg: TConfig, conv: list[str]) -> list[str]:
    cmd = [cfg.bowtie2, "--reorder", "-q", f"--phred{cfg.qs_offset}"]
    if cfg.mode == "local":
        cmd.append("--local")
        min_score = cfg.min_score or "G,20,8"
    elif cfg.mode == "end-to-end":
        cmd.append("--end-to-end")
        min_score = cfg.min_score or "L,-0.4,-0.4"
    else:
        raise AlignError("Unknown bowtie2 alignment mode! Can be either local or end-to-end")
    if cfg.N:
        cmd += ["-N", str(cfg.N)]
    if cfg.L:
        cmd += ["-L", str(cfg.L)]
    if cfg.D:
        cmd += ["-D", str(cfg.D)]
    if cfg.R:
        cmd += ["-R", str(cfg.R)]
    cmd += ["--min-score", min_score]
    if cfg.all_alignments:
        cmd.append("-a")
    elif cfg.k:
        cmd += ["-k", str(cfg.k)]
    cmd += ["-p", str(max(1, cfg.threads))]
    if cfg.paired:
        cmd += ["--no-discordant", "--no-mixed", "--norc", "-1", conv[0], "-2", conv[1],
                "-I", str(cfg.I), "-X", str(cfg.X)]
    elif cfg.reverse_se:
        cmd += ["--nofw", "-U", conv[0]]
    else:
        cmd += ["--norc", "-U", conv[0]]
    cmd += ["-x", cfg.index]
    return cmd


def align(cfg: TConfig) -> dict:
    check_tool(cfg.bowtie2, "bowtie2")
    ver = bowtie2_version(cfg.bowtie2)
    if ver and ver not in SUPPORTED_BOWTIE2:
        log.warning("Bowtie2 version %s has not been tested with meRanTK (tested: %s)", ver,
                    ", ".join(SUPPORTED_BOWTIE2))
    if not (cfg.fastq_fwd or cfg.fastq_rev):
        raise AlignError("Please specify at least one fastq file")
    if cfg.paired and len(cfg.fastq_fwd) != len(cfg.fastq_rev):
        raise AlignError("Unequal number of forward and reverse read files in PE align mode")
    if not cfg.index:
        raise AlignError("No bowtie2 BS index specified")
    if not cfg.id2gene:
        raise AlignError("Please specify a seqID to gene mapping file (--id2gene; format: seqID<TAB>gene<TAB>length)")
    if not 0 <= cfg.max_mm_rate < 1:
        raise AlignError("mismatch ratio should be >= 0 and < 1")
    cfg.gene_map = read_gene_map(cfg.id2gene)
    apply_strandedness(cfg)
    cfg.qs_offset = qual_offset(cfg)
    cfg.tool = "meRanT"
    outs = resolve_outputs(cfg)
    tmp = make_tmpdir(cfg, outs["out_dir"])
    try:
        feeder = ReadFeeder(cfg, tmp, "bowtie2")
        try:
            print("Starting BS mapping mode...")
            proc, stream = start_aligner(bowtie2_command(cfg, feeder.paths), "bowtie2",
                                         os.path.join(tmp, "bowtie2.log"))
            src = BatchReader(cfg)
            col = OutputCollector(cfg, outs, stream.header, tmp)
            n = 0
            for r in run_batches(merge_streams(src, [stream]), analyse_batch, cfg, default_workers(cfg)):
                col.add(r)
                n += 1
            finish_aligner(proc, "bowtie2")
            feeder.finish()
        finally:
            kill_aligners()
            feeder.kill()
        log_read_filters(cfg, src, n)
        print("DONE: BS mapping")
        stats = col.stats
        stats["reads"] = src.total
        stats_tsv = _print_stats(cfg, stats, src, outs)
        res = finalize(cfg, outs, col)
        res["stats"] = dict(stats)
        res["stats_tsv"] = stats_tsv
        res["hist_tsv"] = outs.get("hist_tsv")
        res["stats_plot"] = outs.get("plot")
        return res
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def _print_stats(cfg: TConfig, s: Counter, src, outs: dict) -> str:
    """Print the alignment summary and write it to ``<name>_stats.tsv``."""
    import sys

    unit = "read pairs" if cfg.paired else "reads"
    n = sum(s[k] for k in ("u_unique_tx", "u_unique_gene", "u_amb_gene", "u_amb_pos", "u_unaligned", "u_filtered"))
    r = Report("meRanT alignment summary (Bowtie2, transcriptome)")
    report_inputs(r, cfg, src, n)
    r.section(f"Alignment ({unit}, % of {unit} aligned)")
    uniq = s["u_unique_tx"] + s["u_unique_gene"]
    r.add("assigned to a unique gene", uniq, n)
    r.add("unique transcript", s["u_unique_tx"], n, 1)
    r.add("several transcripts of the gene (longest kept)", s["u_unique_gene"], n, 1)
    if cfg.paired:
        r.add("both mates", s["u_pair_both"], n, 1)
        r.add("one mate only (other mate filtered)", s["u_pair_single"], n, 1)
    r.add("ambiguous: several genes", s["u_amb_gene"], n)
    r.add("ambiguous: several positions in a transcript", s["u_amb_pos"], n)
    r.add("not aligned", s["u_unaligned"], n)
    r.add("all alignments rejected by filters", s["u_filtered"], n)
    r.section("Rejected alignments")
    r.add("unexpected orientation / flag", s["flagFilter"])
    r.add(f"edit distance > {cfg.max_edit_dist} or mismatch rate > {cfg.max_mm_rate}", s["editDistFilter"])
    report_bases(r, s)
    path = r.write_tsv(outs["root"] + "_stats.tsv")
    sys.stderr.write(r.text() + "\n")
    C = P.SERIES
    outcome = [("unique gene", uniq, C[0]), ("ambiguous: several genes", s["u_amb_gene"], C[1]),
               ("ambiguous: several positions", s["u_amb_pos"], C[2]),
               ("rejected by filters", s["u_filtered"], C[3]), ("not aligned", s["u_unaligned"], P.NEUTRAL)]
    pu = 100.0 / max(1, uniq)
    unique = [("unique transcript", s["u_unique_tx"] * pu),
              ("several transcripts of the gene", s["u_unique_gene"] * pu)]
    if cfg.paired:
        unique.insert(0, ("both mates aligned", s["u_pair_both"] * pu))
    outs.update(plot_alignment(cfg, outs["root"], r.title, unit, outcome, unique, s))
    return path
