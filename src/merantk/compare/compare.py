"""Compare methylation calls of two conditions (formerly meRanCompare.pl).

Sites found in only one condition (in at least ``min_rep`` replicates) are written to
``uniq_<A|B>``; sites found in both are tested for differential methylation with the
Cochran-Mantel-Haenszel test (replicates) or Fisher's exact test (one file per condition), and
significant sites (``p < sig`` and ``|log2 FC| >= log2(min_fc)``) are written to
``intersect_<A>_<B>`` and, Benjamini-Hochberg controlled, to ``intersect_<A>_<B>_FDR_<fdr>``.
"""

from __future__ import annotations

import logging
import math
import os
from dataclasses import dataclass, field

import numpy as np

from ..core import stats as st
from ..core.fmt import perl_num

log = logging.getLogger("merantk.compare")


@dataclass
class CompareConfig:
    files_a: list[str]
    files_b: list[str]
    name_a: str = "conditionA"
    name_b: str = "conditionB"
    size_factors_a: list[float] = field(default_factory=list)
    size_factors_b: list[float] = field(default_factory=list)
    min_rep: int = 2
    min_fc: float | None = None
    sig: float = 0.01
    fdr: float = 0.05
    aza: bool = False
    out_dir: str = "."
    # extended analysis (compare/extended.py)
    counts_a: list[str] = field(default_factory=list)
    counts_b: list[str] = field(default_factory=list)
    min_cov: int = 10
    min_delta: float = 0.1
    indep_filter: bool = True
    gtf: str = ""
    chr_prefix: str = ""
    chr_prefix_gff: str = ""
    no_plots: bool = False
    extended: bool = True


@dataclass
class Rep:
    m: list[int] = field(default_factory=list)
    n: list[int] = field(default_factory=list)
    m_norm: list[float] = field(default_factory=list)
    n_norm: list[float] = field(default_factory=list)
    mr: list[str] = field(default_factory=list)
    ps: list[str] = field(default_factory=list)
    pr: list[str] = field(default_factory=list)

    @property
    def r(self) -> int:
        return len(self.m)


def read_calls(path: str, sf: float, cond: str, data: dict) -> None:
    """Read a meRanCall result table (the column layout is taken from the header line)."""
    idx = {"cov": 4, "C_count": 5, "methRate": 6, "p-value_mState": 16, "p-value_mRate": 17}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                hdr = line[1:].rstrip("\n").split("\t")
                for k in list(idx):
                    if k in hdr:
                        idx[k] = hdr.index(k)
                continue
            if line.startswith("No significant") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            m = int(f[idx["C_count"]])
            n = int(f[idx["cov"]]) - m
            key = (f[0], int(f[1]), f[2])
            d = data.setdefault(key, {}).setdefault(cond, Rep())
            d.m.append(m)
            d.n.append(n)
            d.m_norm.append(float(f"{m / sf:.3f}"))
            d.n_norm.append(float(f"{n / sf:.3f}"))
            d.mr.append(f[idx["methRate"]])
            d.ps.append(f[idx["p-value_mState"]] if len(f) > idx["p-value_mState"] else "NaN")
            d.pr.append(f[idx["p-value_mRate"]] if len(f) > idx["p-value_mRate"] else "NaN")


def _comb(pv: list[str]) -> str:
    if any("NaN" in p or "nan" in p for p in pv):
        return "NaN"
    return f"{st.fisher_combine([float(p) for p in pv]):.6e}"


def get_stats(d: Rep, have_sf: bool, no_rep: bool) -> list[str]:
    if no_rep:
        cov = d.m[0] + d.n[0]
        cov_norm = d.m_norm[0] + d.n_norm[0]
        norm = [perl_num(cov_norm), perl_num(d.m_norm[0])] if have_sf else ["NaN", "NaN"]
        return [str(cov), str(d.m[0]), *norm, d.mr[0], d.ps[0], d.pr[0], str(d.r)]
    cov = [m + n for m, n in zip(d.m, d.n, strict=True)]
    cov_norm = [m + n for m, n in zip(d.m_norm, d.n_norm, strict=True)]
    mr = np.array([float(x) for x in d.mr])
    std = float(mr.std()) if mr.size > 1 else 0.0  # population SD as in meRanCompare.pl
    sem = std / math.sqrt(mr.size) if mr.size > 1 else 0.0
    norm = [str(int(np.mean(cov_norm))), str(int(np.mean(d.m_norm)))] if have_sf else ["NaN", "NaN"]
    return [str(int(np.mean(cov))), str(int(np.mean(d.m))), *norm, f"{mr.mean():.3f}", f"{sem:.3f}",
            f"{std:.3f}", _comb(d.ps), _comb(d.pr), str(d.r)]


def _headers(no_rep: bool, aza: bool) -> tuple[list[str], list[str]]:
    if no_rep:
        u = ["cov", "C_count", "norm(cov)", "norm(C_count)", "methRate", "p-value_mState", "p-value_mRate", "rep"]
    else:
        u = ["avg/cov", "avg/C_count", "norm(avg/cov)", "norm(avg/C_count)", "avg/methRate", "sem/methRate",
             "stdev/methRate", "comb/p-value_mState", "comb/p-value_mRate", "rep"]
    base = ["#SeqID", "refPos", "refStrand", "Name"]
    inter = base + ["p-value"] + [f"{c} A" for c in u] + [f"{c} B" for c in u] + \
        ["log2(IP/CTRL)" if aza else "log2(mRate-FC)"]
    return base + u, inter


def _log2(x: float) -> float:
    if x <= 0 or math.isnan(x):
        return float("nan") if math.isnan(x) or x < 0 else float("-inf")
    return math.log2(x)


def run_compare(cfg: CompareConfig) -> dict:
    if not cfg.files_a or not cfg.files_b:
        raise ValueError("Need at least one methylation call file from condition A and condition B")
    have_sf = bool(cfg.size_factors_a and cfg.size_factors_b)
    sfa = cfg.size_factors_a if have_sf else [1.0] * len(cfg.files_a)
    sfb = cfg.size_factors_b if have_sf else [1.0] * len(cfg.files_b)
    if have_sf and (len(sfa) != len(cfg.files_a) or len(sfb) != len(cfg.files_b)):
        raise ValueError("number of size factors does not match the number of files")
    if cfg.aza and not have_sf:
        log.warning("no library size factors specified - library size normalization will be omitted and "
                    "enrichment (fold change) over IP may be incorrect.")
    data: dict = {}
    for f, sf in zip(cfg.files_a, sfa, strict=True):
        read_calls(f, sf, "a", data)
    for f, sf in zip(cfg.files_b, sfb, strict=True):
        read_calls(f, sf, "b", data)
    no_rep = len(cfg.files_a) + len(cfg.files_b) == 2
    min_rep = 1 if no_rep else cfg.min_rep
    log2_min_fc = math.log2(cfg.min_fc) if cfg.min_fc else -1.0

    os.makedirs(cfg.out_dir, exist_ok=True)
    p = lambda name: os.path.join(cfg.out_dir, name)  # noqa: E731
    na, nb = cfg.name_a, cfg.name_b
    uh, ih = _headers(no_rep, cfg.aza)
    files = {
        "ua_bed": p(f"uniq_{na}.bed"), "ua_txt": p(f"uniq_{na}.txt"),
        "ub_bed": p(f"uniq_{nb}.bed"), "ub_txt": p(f"uniq_{nb}.txt"),
        "i_bed": p(f"intersect_{na}_{nb}.bed"), "i_txt": p(f"intersect_{na}_{nb}.txt"),
    }
    fh = {k: open(v, "w") for k, v in files.items()}
    fh["ua_txt"].write("\t".join(uh) + "\n")
    fh["ub_txt"].write("\t".join(uh) + "\n")
    fh["i_txt"].write("\t".join(ih) + "\n")
    fdr_data: list[tuple[float, list[str], int]] = []
    i = 0
    counts = {"uniq_a": 0, "uniq_b": 0, "tested": 0, "significant": 0}
    try:
        for key in sorted(data):
            d = data[key]
            a, b = d.get("a"), d.get("b")
            seqid, pos, strand = key
            name = f"m5C_{i}"
            if b is None and a is not None and a.r >= min_rep:
                fh["ua_bed"].write(f"{seqid}\t{pos - 1}\t{pos}\t{name}\t1000\t{strand}\n")
                fh["ua_txt"].write("\t".join([seqid, str(pos), strand, name, *get_stats(a, have_sf, no_rep)]) + "\n")
                counts["uniq_a"] += 1
                i += 1
                continue
            if a is None and b is not None and b.r >= min_rep:
                fh["ub_bed"].write(f"{seqid}\t{pos - 1}\t{pos}\t{name}\t1000\t{strand}\n")
                fh["ub_txt"].write("\t".join([seqid, str(pos), strand, name, *get_stats(b, have_sf, no_rep)]) + "\n")
                counts["uniq_b"] += 1
                i += 1
                continue
            if a is None or b is None or (a.r < min_rep and b.r < min_rep):
                continue
            tables = []
            for r in range(max(a.r, b.r)):
                t = (a.m[r] if r < a.r else 0, a.n[r] if r < a.r else 0,
                     b.m[r] if r < b.r else 0, b.n[r] if r < b.r else 0)
                if sum(t) > 0:
                    tables.append(t)
            counts["tested"] += 1
            if no_rep:
                pv = float(st.fisher_two_sided(*[[x] for x in tables[0]])[0]) if tables else 1.0
            else:
                pv = st.cmh_test(tables)
            i_this = i
            i += 1
            if math.isnan(pv) or not pv < cfg.sig:
                continue
            sa = get_stats(a, have_sf, no_rep)
            sb = get_stats(b, have_sf, no_rep)
            with np.errstate(divide="ignore", invalid="ignore"):
                if cfg.aza:
                    fc = _log2(float(sa[2]) / float(sb[2])) if have_sf else _log2(float(sa[0]) / float(sb[0]))
                else:
                    fc = _log2(float(sa[4]) / float(sb[4])) if float(sb[4]) else float("inf")
            if not abs(fc) >= log2_min_fc:
                continue
            score = 1000 if pv == 0 else min(1000, int(100 * -math.log10(pv)))
            name = f"m5C_{i_this}"
            fh["i_bed"].write(f"{seqid}\t{pos - 1}\t{pos}\t{name}\t{score}\t{strand}\n")
            row = [seqid, str(pos), strand, name, f"{pv:.6e}", *sa, *sb, f"{fc:.3f}"]
            fh["i_txt"].write("\t".join(row) + "\n")
            fdr_data.append((pv, row, score))
            counts["significant"] += 1
    finally:
        for f in fh.values():
            f.close()

    if cfg.fdr:
        tag = perl_num(cfg.fdr)
        files["fdr_txt"] = p(f"intersect_{na}_{nb}_FDR_{tag}.txt")
        files["fdr_bed"] = p(f"intersect_{na}_{nb}_FDR_{tag}.bed")
        hdr = ih[:5] + ["adjusted p-val"] + ih[5:]
        order, adj = st.bh_adjust(np.array([d[0] for d in fdr_data]))
        n = int((adj <= cfg.fdr).sum()) if len(fdr_data) else 0
        with open(files["fdr_txt"], "w") as ft, open(files["fdr_bed"], "w") as fb:
            ft.write("\t".join(hdr) + "\n")
            if n == 0:
                ft.write(f"No significant m5Cs found at FDR: {tag}\n")
                fb.write(f"No significant m5Cs found at FDR: {tag}\n")
            for rank in range(n):
                pv, row, score = fdr_data[order[rank]]
                r = row[:5] + [f"{adj[rank]:.6e}"] + row[5:]
                ft.write("\t".join(r) + "\n")
                fb.write(f"{r[0]}\t{int(r[1]) - 1}\t{r[1]}\t{r[3]}\t{score}\t{r[2]}\n")
        counts["fdr_significant"] = n
    res_ext: dict = {}
    if cfg.extended and not cfg.aza:
        from .extended import run_extended

        ext = run_extended(cfg, no_rep)
        files.update({f"compare_{k}": v for k, v in ext["files"].items()})
        res_ext = ext["counts"]
    return {"files": files, "counts": counts, "extended": res_ext}
