"""Bisulfite read mapping to a genome with HISAT2 (formerly meRanGh.pl) or STAR (meRanGs.pl).

Converted reads are aligned to two converted genomes (C->T and G->A) at the same time; the two
aligner outputs are merged per read. Alignments are filtered for the expected orientation (forward
reads must align to the + strand of the C->T and the - strand of the G->A genome, the reverse for
reverse reads / mates), then reads are classified as unique or multi mappers:

* alignments to only one genome: unique if there is exactly one;
* one alignment on each genome: the better alignment score wins, ties are multi mappers;
* one alignment on one genome, several on the other: unique only if the single alignment scores
  strictly better than all others, else all alignments scoring at least as good plus the single
  one are reported as multi mappers;
* several on both: multi mapper.

Final records carry the tags ``AS NM MD NH HI YG YR`` (YG: genome, YR: read conversion).
"""

from __future__ import annotations

import glob
import logging
import os
import re
import shutil
import subprocess
import sys
from collections import Counter
from dataclasses import dataclass, field

from ..core import plots as P
from ..core.io import ensure_dir, open_text
from ..core.mbias import MBias
from ..core.seq import C2T_REF, G2A_REF, convert_fasta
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
    unit_outcome,
)

log = logging.getLogger("merantk.genome")

FINAL_TAGS = ("AS", "NM", "MD", "NH", "HI", "YG", "YR")
GENOMES = ("C2T", "G2A")


@dataclass
class GenomeConfig(AlignConfig):
    aligner: str = "hisat2"  # or "star"
    aligner_cmd: str = ""
    idx_dir: str = ""
    idx_c2t: str = ""
    idx_g2a: str = ""
    gtf: str = ""
    mm_filter: bool = True  # HISAT2: filter on NM (edit distance) and XM (mismatch rate)
    aligner_opts: dict[str, str] = field(default_factory=dict)
    # STAR specific
    sjdb_overhang: int = 100
    gtf_tag_ept: str = "transcript_id"
    gtf_tag_epg: str = "gene_id"
    dt_max_bases: int = 20


# =========================================================================== analysis


def _final_record(f: list[str], genome: str, read_conv: str, nh: int, hi: int) -> list[str]:
    t = S.tags(f)
    flag = int(f[1])
    if hi > 1:
        flag |= 0x100
    else:
        flag &= ~0x100
    out = f[:11]
    out[1] = str(flag)
    t["NH"] = ("i", str(nh))
    t["HI"] = ("i", str(hi))
    t["YG"] = ("Z", genome)
    t["YR"] = ("Z", read_conv)
    out += [f"{k}:{t[k][0]}:{t[k][1]}" for k in FINAL_TAGS if k in t]
    return out


def _mm_ok(cfg: GenomeConfig, f: list[str], mapped_len: int) -> bool:
    if not cfg.mm_filter:
        return True
    nm = S.tag_int(f, "NM", 0) or 0
    xm = S.tag_int(f, "XM", 0) or 0
    return not (nm > cfg.max_edit_dist or xm / max(1, mapped_len) > cfg.max_mm_rate)


def _as(f: list[str] | None) -> int:
    return (S.tag_int(f, "AS", 0) or 0) if f is not None else 0


def _decide(c2t: list, g2a: list, score) -> tuple[bool, list[tuple[str, object]]]:
    """Unique/multi decision. Returns (unique, [(genome, alignment), ...])."""
    nc, ng = len(c2t), len(g2a)
    if nc and not ng:
        return nc == 1, [("C2T", a) for a in c2t]
    if ng and not nc:
        return ng == 1, [("G2A", a) for a in g2a]
    if nc == 1 and ng == 1:
        sc, sg = score(c2t[0]), score(g2a[0])
        if sc > sg:
            return True, [("C2T", c2t[0])]
        if sg > sc:
            return True, [("G2A", g2a[0])]
        return False, [("C2T", c2t[0]), ("G2A", g2a[0])]
    if nc == 1:
        sc = score(c2t[0])
        if all(sc > score(a) for a in g2a):
            return True, [("C2T", c2t[0])]
        return False, [("G2A", a) for a in g2a if score(a) >= sc] + [("C2T", c2t[0])]
    if ng == 1:
        sg = score(g2a[0])
        if all(sg > score(a) for a in c2t):
            return True, [("G2A", g2a[0])]
        return False, [("C2T", a) for a in c2t if score(a) >= sg] + [("G2A", g2a[0])]
    return False, [("C2T", a) for a in c2t] + [("G2A", a) for a in g2a]


def analyse_batch(batch: list, cfg: GenomeConfig) -> BatchResult:
    res = BatchResult()
    if cfg.mbias_plot:
        res.mbias = MBias(cfg.mbias_qs, cfg.qs_offset or 33)
    for u, per in batch:
        if cfg.paired:
            _analyse_pe(u, per, cfg, res)
        else:
            _analyse_se(u, per, cfg, res)
    return res


def _analyse_se(u, per: list, cfg: GenomeConfig, res: BatchResult) -> None:
    st = res.stats
    rev = cfg.reverse_se
    read_conv = "G2A" if rev else "C2T"
    mate = 1 if rev else 0
    c2t_recs, g2a_recs = per
    if not c2t_recs and not g2a_recs or all(int(f[1]) & 0x4 for f in c2t_recs + g2a_recs):
        st["unal"] += 1
        st["u_unaligned"] += 1
        res.unal.append((u.file_idx, 0, u.recs[0].text()))
        return
    kept: dict[str, list] = {"C2T": [], "G2A": []}
    for genome, recs in (("C2T", c2t_recs), ("G2A", g2a_recs)):
        for f in recs:
            flag = int(f[1])
            if flag & 0x4:
                continue
            reverse = bool(flag & 0x10)
            # C2T genome: forward reads align to +, G2A genome: to -; reverse reads the opposite
            if reverse != ((genome == "G2A") != rev):
                st["filteredAL"] += 1
                continue
            clips = S.soft_clipped_f(f)
            if not _mm_ok(cfg, f, len(f[9]) - clips[0] - clips[1]):
                st["mismatchAL"] += 1
                continue
            kept[genome].append((f, clips))
    unique, final = _decide(kept["C2T"], kept["G2A"], lambda a: _as(a[0]))
    if not final:
        st["unal"] += 1
        st["u_filtered"] += 1
        res.unal.append((u.file_idx, 0, u.recs[0].text()))
        return
    unit_outcome(st, unique, final[0][0], any("N" in f[5] for _, (f, _c) in final))
    name = u.recs[0].name()
    orig = u.recs[0].seq.decode()
    nh = len(final)
    for hi, (genome, (f, clips)) in enumerate(final, 1):
        f[0] = name
        S.restore_seq(f, orig)
        out = _final_record(f, genome, read_conv, nh, hi)
        res.sam_u.append(S.to_line(out)) if unique else res.sam_m.append(S.to_line(out))
        if unique:
            st["uniqMapper"] += 1
            record_metrics(st, out)
            res.mapped_u.add(f[2])
            if res.mbias is not None:
                lc, rc = S.mbias_clips(f, clips)
                res.mbias.add(u.recs[0].seq, u.recs[0].qual, lc, rc, mate)
        else:
            res.mapped_m.add(f[2])


def _sort_mates(pair: list[list[str]]) -> list[list[str]]:
    a, b = pair
    return [a, b] if int(a[1]) & 0x40 else [b, a]


def _filter_pairs(genome: str, recs: list[list[str]], cfg: GenomeConfig, st: Counter) -> list:
    out = []
    for i in range(0, len(recs) - 1, 2):
        m = _sort_mates(recs[i:i + 2])
        f1, f2 = int(m[0][1]), int(m[1][1])
        if f1 & 0x4 and f2 & 0x4:
            continue
        clips = [S.soft_clipped_f(x) for x in m]
        ml = [len(x[9]) - c[0] - c[1] for x, c in zip(m, clips, strict=True)]
        p1, p2 = int(m[0][3]), int(m[1][3])
        dt = cfg.dovetail
        bad = (m[0][2] != m[1][2]
               or (not f1 & 0x2 and not f2 & 0x2 and not dt)
               or (f1 & 0x10 and f2 & 0x10)
               or (not f1 & 0x10 and not f2 & 0x10))
        if not bad and not dt:
            if genome == "C2T":
                bad = p1 > p2 or p1 + ml[0] > p2 + ml[1]
            else:
                bad = p1 < p2 or p1 + ml[0] < p2 + ml[1]
        if bad:
            st["discordantAL"] += 2
            continue
        mates: list = list(m)
        for k in (0, 1):
            reverse = bool(int(mates[k][1]) & 0x10)
            # C2T: mate 1 forward, mate 2 reverse; G2A: the opposite
            expect_rev = (k == 1) if genome == "C2T" else (k == 0)
            if reverse != expect_rev:
                st["filteredAL"] += 1
                mates[k] = None
            elif not _mm_ok(cfg, mates[k], ml[k]):
                st["mismatchAL"] += 1
                mates[k] = None
        if mates[0] is None and mates[1] is None:
            continue
        if mates[0] is None or mates[1] is None:
            S.unpair(mates[0] if mates[0] is not None else mates[1])
        out.append((mates, clips))
    return out


def _analyse_pe(u, per: list, cfg: GenomeConfig, res: BatchResult) -> None:
    st = res.stats
    c2t_recs, g2a_recs = per
    if not c2t_recs and not g2a_recs or all(int(f[1]) & 0x4 for f in c2t_recs + g2a_recs):
        st["unal"] += 2
        st["u_unaligned"] += 1
        res.unal.append((u.file_idx, 0, u.recs[0].text()))
        res.unal.append((u.file_idx, 1, u.recs[1].text()))
        return
    kept = {g: _filter_pairs(g, r, cfg, st) for g, r in (("C2T", c2t_recs), ("G2A", g2a_recs))}
    unique, final = _decide(kept["C2T"], kept["G2A"], lambda a: _as(a[0][0]) + _as(a[0][1]))
    if not final:
        st["unal"] += 2
        st["u_filtered"] += 1
        res.unal.append((u.file_idx, 0, u.recs[0].text()))
        res.unal.append((u.file_idx, 1, u.recs[1].text()))
        return
    unit_outcome(st, unique, final[0][0], any(f is not None and "N" in f[5] for _, (ms, _c) in final for f in ms),
                 both=all(m is not None for m in final[0][1][0]))
    name = u.recs[0].name()
    origs = [u.recs[0].seq.decode(), u.recs[1].seq.decode()]
    nh = len(final)
    for hi, (genome, (mates, clips)) in enumerate(final, 1):
        for k, f in enumerate(mates):
            if f is not None:
                f[0] = name
                S.restore_seq(f, origs[k])
        clips = list(clips)
        if cfg.fix_mate_overlap and mates[0] is not None and mates[1] is not None:
            if S.fix_overlap(mates[0], mates[1], clips[0], clips[1], cfg.hard_clip_mo):
                clips = [S.end_clips(m[5]) for m in mates]
                if unique:
                    st["m_overlap_fixed"] += 1
        for k, f in enumerate(mates):
            if f is None:
                continue
            out = _final_record(f, genome, "C2T" if k == 0 else "G2A", nh, hi)
            if unique:
                res.sam_u.append(S.to_line(out))
                st["uniqMapper"] += 1
                record_metrics(st, out)
                res.mapped_u.add(f[2])
                if res.mbias is not None:
                    lc, rc = S.mbias_clips(f, clips[k])
                    res.mbias.add(u.recs[k].seq, u.recs[k].qual, lc, rc, k)
            else:
                res.sam_m.append(S.to_line(out))
                res.mapped_m.add(f[2])


# =========================================================================== index building


def _fasta_files(fasta: str) -> list[str]:
    files: list[str] = []
    for part in fasta.split(","):
        hits = sorted(glob.glob(part))
        files.extend(hits if hits else [part])
    for f in files:
        if not os.access(f, os.R_OK):
            raise AlignError(f"Could not read: {f}")
    return files


def mkbsidx_hisat2(fasta: str, idx_dir: str, threads: int = 1, hisat2_build: str = "hisat2-build") -> None:
    check_tool(hisat2_build, "hisat2-build")
    files = _fasta_files(fasta)
    procs = []
    for conv, table in (("C2T", C2T_REF), ("G2A", G2A_REF)):
        d = ensure_dir(os.path.join(idx_dir, conv))
        out = os.path.join(d, f"meRanGh_{conv}.fa")
        with open(out, "wb") as fo:
            for f in files:
                print(f"BS converting reference: {f} -> {out}")
                tmp = out + ".part"
                convert_fasta(f, tmp, table)
                with open(tmp, "rb") as fi:
                    shutil.copyfileobj(fi, fo)
                os.unlink(tmp)
        cmd = [hisat2_build, "-p", str(max(1, threads // 2)), "-q", "-o", "3", "-f", out, out[:-3]]
        log.info("Indexing %s converted genome: %s", conv, " ".join(cmd))
        procs.append((conv, subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)))
    for conv, p in procs:
        out, _ = p.communicate()
        if p.returncode != 0 or "[FAILED]" in out:
            raise AlignError(f"FAILED to build the BS index for {conv} conversion:\n{out}")
        print(f"Finished building the BS index for {conv} conversion")
    print(f"\nDone with BS index generation. Your meRanGh BS index was stored under: {os.path.abspath(idx_dir)}\n"
          "You may use this directory with the '-id' option in the 'align' runMode, or assign it to the "
          "'BS_HISAT2_IDX' environment variable.\n")


STAR_RAM_DEFAULT = 31000000000


def mkbsidx_star(fasta: str, idx_dir: str, threads: int = 1, star: str = "STAR", gtf: str = "",
                 tag_ept: str = "transcript_id", tag_epg: str = "gene_id", sjdb_overhang: int = 100,
                 ram: int = STAR_RAM_DEFAULT, extra: list[str] | None = None) -> None:
    check_tool(star, "STAR")
    files = _fasta_files(fasta)
    procs = []
    for conv, table in (("C2T", C2T_REF), ("G2A", G2A_REF)):
        d = ensure_dir(os.path.join(idx_dir, conv))
        fdir = ensure_dir(os.path.join(d, "fasta"))
        conv_files = []
        for f in files:
            base, suf = os.path.splitext(os.path.basename(f))
            out = os.path.join(fdir, f"{base}_{conv}{suf}")
            print(f"BS converting reference: {f} -> {out}")
            convert_fasta(f, out, table)
            conv_files.append(out)
        tmp = os.path.join(idx_dir, f"_{conv}_STAR_tmp")
        shutil.rmtree(tmp, ignore_errors=True)
        cmd = [star, "--runMode", "genomeGenerate", "--runThreadN", str(max(1, threads // 2)),
               "--outTmpDir", tmp, "--genomeDir", d, "--genomeFastaFiles", *conv_files]
        if gtf:
            cmd += ["--sjdbGTFfile", gtf, "--sjdbGTFtagExonParentTranscript", tag_ept,
                    "--sjdbGTFtagExonParentGene", tag_epg, "--sjdbOverhang", str(sjdb_overhang)]
        cmd += ["--limitGenomeGenerateRAM", str(ram), "--outFileNamePrefix", os.path.join(d, "")]
        cmd += extra or []
        log.info("Indexing %s converted genome: %s", conv, " ".join(cmd))
        procs.append((conv, subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)))
    for conv, p in procs:
        out, _ = p.communicate()
        sys.stdout.write(out)
        if p.returncode != 0:
            raise AlignError(f"FAILED to build the STAR BS index for {conv} conversion")
    print(f"\nDone with BS index generation. Your meRanGs BS index was stored under: {os.path.abspath(idx_dir)}\n"
          "You may use this directory with the '-id' option in the 'align' runMode, or assign it to the "
          "'BS_STAR_IDX' environment variable.\n")


def extract_splice_sites(gtf: str, out: str) -> str:
    """HISAT2 splice site file from a GTF (port of hisat2's extract_splice_sites.py)."""
    trans: dict[str, list] = {}
    with open_text(gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            line = line.split("#")[0].strip()
            f = line.split("\t")
            if len(f) < 9 or f[2] != "exon":
                continue
            left, right = int(f[3]), int(f[4])
            if left >= right:
                continue
            attrs = {}
            for a in re.split(r";\s?", f[8]):
                kv = a.strip().split(None, 1)
                if len(kv) == 2:
                    attrs[kv[0]] = kv[1].replace('"', "")
            if "gene_id" not in attrs or "transcript_id" not in attrs:
                continue
            t = trans.setdefault(attrs["transcript_id"], [f[0], f[6], []])
            t[2].append((left, right))
    junctions = set()
    for chrom, strand, exons in trans.values():
        exons.sort()
        merged = [list(exons[0])]
        for s, e in exons[1:]:
            if s - merged[-1][1] <= 5:
                merged[-1][1] = e
            else:
                merged.append([s, e])
        for i in range(1, len(merged)):
            junctions.add((chrom, merged[i - 1][1], merged[i][0], strand))
    with open(out, "w") as fo:
        for chrom, l, r, strand in sorted(junctions):
            fo.write(f"{chrom}\t{l - 1}\t{r - 1}\t{strand}\n")
    return out


# =========================================================================== aligner commands

STAR_DEFAULTS: dict[str, str] = {
    "genomeLoad": "NoSharedMemory",
    "readMatesLengthsIn": "NotEqual",
    "limitIObufferSize": "30000000 50000000",
    "limitSjdbInsertNsj": "1000000",
    "outSAMmode": "Full",
    "outSAMstrandField": "None",
    "outSAMprimaryFlag": "AllBestScore",
    "outSJfilterReads": "All",
    "outFilterType": "Normal",
    "outFilterMultimapNmax": "10",
    "outFilterMultimapScoreRange": "1",
    "outFilterScoreMin": "0",
    "outFilterScoreMinOverLread": "0.9",
    "outFilterMatchNmin": "0",
    "outFilterMatchNminOverLread": "0.9",
    "outFilterMismatchNmax": "2",
    "outFilterMismatchNoverLmax": "0.05",
    "outFilterMismatchNoverReadLmax": "0.1",
    "outFilterIntronMotifs": "RemoveNoncanonicalUnannotated",
    "outSJfilterCountUniqueMin": "3 1 1 1",
    "outSJfilterCountTotalMin": "3 1 1 1",
    "outSJfilterOverhangMin": "25 12 12 12",
    "outSJfilterDistToOtherSJmin": "10 0 5 10",
    "outSJfilterIntronMaxVsReadN": "50000 100000 200000",
    "clip5pNbases": "0",
    "clip3pNbases": "0",
    "clip3pAfterAdapterNbases": "0",
    "clip3pAdapterSeq": "",
    "clip3pAdapterMMp": "0.1",
    "winBinNbits": "16",
    "winAnchorDistNbins": "9",
    "winFlankNbins": "4",
    "winAnchorMultimapNmax": "50",
    "scoreGap": "0",
    "scoreGapNoncan": "-8",
    "scoreGapGCAG": "-4",
    "scoreGapATAC": "-8",
    "scoreStitchSJshift": "1",
    "scoreGenomicLengthLog2scale": "-0.25",
    "scoreDelBase": "-2",
    "scoreDelOpen": "-2",
    "scoreInsOpen": "-2",
    "scoreInsBase": "-2",
    "seedSearchLmax": "0",
    "seedSearchStartLmax": "50",
    "seedSearchStartLmaxOverLread": "1",
    "seedPerReadNmax": "1000",
    "seedPerWindowNmax": "50",
    "seedNoneLociPerWindow": "10",
    "seedMultimapNmax": "10000",
    "alignIntronMin": "21",
    "alignIntronMax": "0",
    "alignMatesGapMax": "0",
    "alignTranscriptsPerReadNmax": "10000",
    "alignSJoverhangMin": "5",
    "alignSJDBoverhangMin": "3",
    "alignSplicedMateMapLmin": "0",
    "alignSplicedMateMapLminOverLmate": "0.9",
    "alignWindowsPerReadNmax": "10000",
    "alignTranscriptsPerWindowNmax": "100",
    "alignEndsType": "Local",
    "alignSoftClipAtReferenceEnds": "Yes",
    "chimSegmentMin": "0",
    "chimScoreMin": "0",
    "chimScoreDropMax": "20",
    "chimScoreSeparation": "10",
    "chimScoreJunctionNonGTAG": "-1",
    "chimJunctionOverhangMin": "20",
    "sjdbFileChrStartEnd": "",
    "sjdbGTFchrPrefix": "",
    "sjdbGTFfeatureExon": "exon",
    "sjdbScore": "2",
    "sjdbInsertSave": "Basic",
}
STAR_MULTI = {"outSJfilterCountUniqueMin": 4, "outSJfilterCountTotalMin": 4, "outSJfilterOverhangMin": 4,
              "outSJfilterDistToOtherSJmin": 4, "outSJfilterIntronMaxVsReadN": 3}

HISAT2_OPTS: dict[str, type | None] = {  # name -> value type (None: flag)
    "trim5": int, "trim3": int, "n-ceil": str, "ignore-quals": None, "nofw": None, "norc": None,
    "pen-cansplice": int, "pen-noncansplice": int, "pen-canintronlen": str, "pen-noncanintronlen": str,
    "min-intronlen": int, "max-intronlen": int, "novel-splicesite-outfile": str,
    "novel-splicesite-infile": str, "no-temp-splicesite": None, "no-spliced-alignment": None,
    "transcriptome-mapping-only": None, "remove-chrname": None, "add-chrname": None, "omit-sec-seq": None,
    "offrate": int, "ma": int, "mp": str, "sp": str, "np": int, "rdg": str, "rfg": str, "score-min": str,
    "k": int, "minins": int, "maxins": int, "met-file": str,
}
_FUNC_RE = re.compile(r"^[CLSG],-?\d+(\.\d+)?,-?\d+(\.\d+)?$")
_PAIR_RE = re.compile(r"^\d+,\d+$")
HISAT2_CHECKS = {"n-ceil": (_FUNC_RE, "L,0,0.15"), "pen-canintronlen": (_FUNC_RE, "G,-8,1"),
                 "pen-noncanintronlen": (_FUNC_RE, "G,-8,1"), "score-min": (_FUNC_RE, "L,0.0,-0.2"),
                 "mp": (_PAIR_RE, "6,2"), "sp": (_PAIR_RE, "1,2"), "rdg": (_PAIR_RE, "5,3"),
                 "rfg": (_PAIR_RE, "5,3")}


def tool_version(cmd: list[str]) -> str:
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
    except (OSError, subprocess.TimeoutExpired):
        return ""
    return (r.stdout or r.stderr).strip().splitlines()[0] if (r.stdout or r.stderr).strip() else ""


def _version_tuple(v: str) -> tuple[int, ...]:
    m = re.search(r"(\d+)\.(\d+)\.(\d+)", v)
    return tuple(int(x) for x in m.groups()) if m else (0, 0, 0)


def hisat2_commands(cfg: GenomeConfig, convs: list[list[str]], tmp: str) -> list[list[str]]:
    """HISAT2 command lines for the C2T and G2A index; ``convs``: the read files of each."""
    idx = idx_paths(cfg)
    base = [hisat2_align_binary(cfg.aligner_cmd or "hisat2", idx[0]), "--wrapper", "basic-0", "--reorder", "--quiet"]
    if cfg.paired:
        if not cfg.dovetail:
            base.append("--no-discordant")
        base.append("--no-mixed")
    if cfg.qs_offset == 64:
        base.append("--phred64")
    base += ["-p", str(max(1, cfg.threads // 2))]
    for k in sorted(cfg.aligner_opts):
        v = cfg.aligner_opts[k]
        typ = HISAT2_OPTS.get(k, str)
        if k in HISAT2_CHECKS and v is not None and not HISAT2_CHECKS[k][0].match(str(v)):
            log.warning("Invalid hisat2 %s: %s, using default %s", k, v, HISAT2_CHECKS[k][1])
            v = HISAT2_CHECKS[k][1]
        if typ is None:
            if v not in (None, False, "", "0"):
                base.append(f"--{k}")
        elif v is not None and v != "":
            base += ["-k" if k == "k" else f"--{k}", str(v)]
    if cfg.gtf:
        ss = extract_splice_sites(cfg.gtf, os.path.join(tmp, "splice_sites.txt"))
        base += ["--known-splicesite-infile", ss]
    cmds = []
    for conv, ix in zip(convs, idx, strict=True):
        if cfg.paired:
            reads = ["-1", conv[0], "-2", conv[1], "--rna-strandness", "FR", "--fr"]
        else:
            reads = ["-U", conv[0], "--rna-strandness", "R" if cfg.reverse_se else "F"]
        cmds.append(base + reads + ["-x", ix])
    return cmds


def hisat2_align_binary(hisat2: str, index: str) -> str:
    """The aligner binary behind the ``hisat2`` (Perl) wrapper. The wrapper cannot read from named
    pipes (it insists on regular files and reads the first file once more for read length
    statistics), so the binary it would choose (small or large index) is called directly."""
    exe = shutil.which(hisat2)
    if exe is None:
        raise AlignError(f"Cannot find {hisat2}")
    d = os.path.dirname(os.path.realpath(exe))
    large = os.path.isfile(index + ".1.ht2l") and not os.path.isfile(index + ".1.ht2")
    binary = os.path.join(d, "hisat2-align-l" if large else "hisat2-align-s")
    if not os.access(binary, os.X_OK):
        if os.path.basename(exe).startswith("hisat2-align"):
            return exe
        raise AlignError(f"Cannot find {os.path.basename(binary)} next to {exe}")
    return binary


def idx_paths(cfg: GenomeConfig) -> tuple[str, str]:
    if cfg.aligner == "hisat2":
        if not cfg.idx_dir:
            raise AlignError("No hisat2 index dir specified")
        return (os.path.join(cfg.idx_dir, "C2T", "meRanGh_C2T"), os.path.join(cfg.idx_dir, "G2A", "meRanGh_G2A"))
    c2t = cfg.idx_c2t or (os.path.join(cfg.idx_dir, "C2T") if cfg.idx_dir else "")
    g2a = cfg.idx_g2a or (os.path.join(cfg.idx_dir, "G2A") if cfg.idx_dir else "")
    if not c2t or not g2a:
        raise AlignError("No STAR BS index specified (--index-dir or --index-c2t/--index-g2a)")
    return c2t, g2a


def _star_index_overhang(idx: str) -> int | None:
    p = os.path.join(idx, "genomeParameters.txt")
    if not os.path.isfile(p):
        raise AlignError(f"the supplied BS index in {idx} does not exist or is corrupted; "
                         "recreate it with the 'mkbsidx' run mode")
    with open(p) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] == "sjdbOverhang" and len(f) > 1:
                try:
                    return int(f[1])
                except ValueError:
                    return None
    return None


def star_commands(cfg: GenomeConfig, convs: list[list[str]], tmp: str) -> list[list[str]]:
    """STAR command lines for the C2T and G2A index; ``convs``: the read files of each."""
    star = cfg.aligner_cmd or "STAR"
    ver = _version_tuple(tool_version([star, "--version"]))
    idx = idx_paths(cfg)
    opts = dict(STAR_DEFAULTS)
    opts.update({k: str(v) for k, v in cfg.aligner_opts.items() if v is not None})
    if ver < (2, 7, 0):
        opts["limitIObufferSize"] = opts["limitIObufferSize"].split()[0]
    # no --outSAMorder PairedKeepInputOrder: the output is put back into input order by read number
    # (STAR otherwise keeps every chunk not yet consumed in a temporary file)
    inv = ["--runMode", "alignReads", "--outStd", "SAM", "--outReadsUnmapped", "None",
           "--outSAMunmapped", "Within", "KeepPairs",
           "--outSAMattributes", "NH", "HI", "AS", "nM", "NM", "MD"]
    if ver >= (2, 5, 2) and not cfg.dovetail:
        inv += ["--alignEndsProtrude", "0"]
    if cfg.dovetail:
        if ver < (2, 6, 1):
            raise AlignError("Allowing dovetail reads works only with STAR version >= 2.6.1d")
        opts["alignEndsProtrude"] = f"{cfg.dt_max_bases} ConcordantPair"
    if cfg.qs_offset == 64:
        inv += ["--outQSconversionAdd", "-31"]
    if cfg.gtf:
        if opts.get("genomeLoad", "NoSharedMemory") != "NoSharedMemory":
            raise AlignError("on the fly junction insertion cannot be used with shared memory genome "
                             "(use --star-opt genomeLoad=NoSharedMemory)")
        ov = _star_index_overhang(idx[0])
        sjo = cfg.sjdb_overhang
        if ov is not None and ov != sjo and ov > 0:
            log.warning("sjdbOverhang (%d) differs from the BS index (%d), using %d", sjo, ov, ov)
            sjo = ov
        opts.update({"sjdbGTFfile": cfg.gtf, "sjdbGTFtagExonParentTranscript": cfg.gtf_tag_ept,
                     "sjdbGTFtagExonParentGene": cfg.gtf_tag_epg, "sjdbOverhang": str(sjo)})
    else:
        _star_index_overhang(idx[0])
        _star_index_overhang(idx[1])
    opts["runThreadN"] = str(max(1, cfg.threads // 2))
    args: list[str] = []
    for k, v in opts.items():
        if v == "" or k == "limitGenomeGenerateRAM":
            continue
        args += [f"--{k}", *v.split()]
    cmds = []
    for i, conv_name in enumerate(GENOMES):
        reads = ["--readFilesIn", *convs[i]]
        prefix = os.path.join(tmp, f"STAR_{conv_name}_")
        cmds.append([star, *inv, *args, *reads, "--genomeDir", idx[i], "--outFileNamePrefix", prefix,
                     "--outTmpDir", os.path.join(tmp, f"STAR_{conv_name}_tmp")])
    return cmds


# =========================================================================== driver


def align(cfg: GenomeConfig) -> dict:
    name = "HISAT2" if cfg.aligner == "hisat2" else "STAR"
    cfg.tool = "meRanGh" if cfg.aligner == "hisat2" else "meRanGs"
    cfg.mm_filter = cfg.aligner == "hisat2"
    check_tool(cfg.aligner_cmd or ("hisat2" if cfg.aligner == "hisat2" else "STAR"), name)
    if not (cfg.fastq_fwd or cfg.fastq_rev):
        raise AlignError("Please specify at least one fastq file")
    if cfg.paired and len(cfg.fastq_fwd) != len(cfg.fastq_rev):
        raise AlignError("Unequal number of forward and reverse read files in PE align mode")
    if cfg.dovetail and cfg.fix_mate_overlap:
        raise AlignError("Allowing dovetail (--dovetail) reads and removing overlapping sequence from a pair "
                         "(--fix-mate-overlap) are mutually exclusive options!")
    if not 0 <= cfg.max_mm_rate < 1:
        raise AlignError("mismatch ratio should be >= 0 and < 1")
    if cfg.bg_scale not in ("", "log2", "log10"):
        log.warning("Unknown bedGraph scaling %s, not scaling", cfg.bg_scale)
        cfg.bg_scale = ""
    apply_strandedness(cfg)
    cfg.qs_offset = qual_offset(cfg)
    outs = resolve_outputs(cfg)
    tmp = make_tmpdir(cfg, outs["out_dir"])
    try:
        star = cfg.aligner != "hisat2"
        # STAR does not need the original read names (they are restored from the input), so it
        # gets read numbers and may write its output in any order: PairedKeepInputOrder made STAR
        # buffer all of its output in temporary chunk files. HISAT2 seeds its random generator
        # with the read name, so it keeps the meRanGh names (with /1, /2) and --reorder.
        names = "index" if star else "suffix"
        feeders = [ReadFeeder(cfg, tmp, g, names) for g in GENOMES]
        try:
            cmds = (hisat2_commands if not star else star_commands)(cfg, [f.paths for f in feeders], tmp)
            print("Starting BS mapping mode...")
            p1, s1 = start_aligner(cmds[0], f"{name} (C2T)", os.path.join(tmp, "C2T.log"), by_index=star)
            p2, s2 = start_aligner(cmds[1], f"{name} (G2A)", os.path.join(tmp, "G2A.log"), by_index=star)
            src = BatchReader(cfg, names=not star)
            outs["amb"] = None
            col = OutputCollector(cfg, outs, s1.header, tmp)
            n = 0
            for r in run_batches(merge_streams(src, [s1, s2]), analyse_batch, cfg, default_workers(cfg)):
                col.add(r)
                n += 1
            finish_aligner(p1, f"{name} (C2T)")
            finish_aligner(p2, f"{name} (G2A)")
            for f in feeders:
                f.finish()
        finally:
            kill_aligners()
            for f in feeders:
                f.kill()
        log_read_filters(cfg, src, n)
        print("DONE: BS mapping")
        stats = col.stats
        stats["reads"] = src.total
        if stats["reads"] == 0:
            raise AlignError("No reads aligned, check input files")
        stats_tsv = _print_stats(cfg, stats, src, outs)
        res = finalize(cfg, outs, col)
        res["stats"] = dict(stats)
        res["stats_tsv"] = stats_tsv
        res["hist_tsv"] = outs.get("hist_tsv")
        res["stats_plot"] = outs.get("plot")
        return res
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def _print_stats(cfg: GenomeConfig, s: Counter, src, outs: dict) -> str:
    """Print the alignment summary and write it to ``<name>_stats.tsv``."""
    unit = "read pairs" if cfg.paired else "reads"
    n = s["u_unique"] + s["u_multi"] + s["u_unaligned"] + s["u_filtered"]
    r = Report(f"{cfg.tool} alignment summary ({'STAR' if cfg.aligner == 'star' else 'HISAT2'})")
    report_inputs(r, cfg, src, n)
    r.section(f"Alignment ({unit}, % of {unit} aligned)")
    r.add("uniquely aligned", s["u_unique"], n)
    if cfg.paired:
        r.add("both mates", s["u_pair_both"], n, 1)
        r.add("one mate only (other mate filtered)", s["u_pair_single"], n, 1)
    r.add("RNA from + strand (C2T genome)", s["u_plus"], n, 1)
    r.add("RNA from - strand (G2A genome)", s["u_minus"], n, 1)
    r.add("spliced", s["u_spliced"], n, 1)
    r.add("multi-mapping (equally good alignments)", s["u_multi"], n)
    r.add("not aligned", s["u_unaligned"], n)
    r.add("all alignments rejected by filters", s["u_filtered"], n)
    r.section("Rejected alignments")
    r.add("wrong orientation for the genome strand", s["filteredAL"])
    if cfg.paired:
        r.add("discordant mates", s["discordantAL"])
    if cfg.mm_filter:
        r.add(f"mismatch filter (NM > {cfg.max_edit_dist} or rate > {cfg.max_mm_rate})", s["mismatchAL"])
    report_bases(r, s)
    path = r.write_tsv(outs["root"] + "_stats.tsv")
    sys.stderr.write(r.text() + "\n")
    C = P.SERIES
    if cfg.paired:
        outcome = [("unique, both mates", s["u_pair_both"], C[0]), ("unique, one mate", s["u_pair_single"], C[2])]
    else:
        outcome = [("unique", s["u_unique"], C[0])]
    outcome += [("multi-mapping", s["u_multi"], C[1]), ("rejected by filters", s["u_filtered"], C[3]),
                ("not aligned", s["u_unaligned"], P.NEUTRAL)]
    pu = 100.0 / max(1, s["u_unique"])
    unique = [("RNA + strand (C2T genome)", s["u_plus"] * pu), ("RNA - strand (G2A genome)", s["u_minus"] * pu),
              ("spliced", s["u_spliced"] * pu)]
    if cfg.paired:
        unique.insert(0, ("both mates aligned", s["u_pair_both"] * pu))
    outs.update(plot_alignment(cfg, outs["root"], r.title, unit, outcome, unique, s))
    return path
