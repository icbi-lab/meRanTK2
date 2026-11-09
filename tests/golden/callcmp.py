"""Comparison of meRanCall result tables (Perl golden vs. Python)."""

from __future__ import annotations

import math

# columns of the result table
COLS = ["SeqID", "refPos", "refStrand", "refBase", "cov", "C_count", "methRate", "mut_count", "mutRate", "CR",
        "SNR", "CalledBase", "CB_count", "state", "95_CI_lower", "95_CI_upper", "p-value_mState", "p-value_mRate",
        "score", "seqContext", "geneName", "candidateName"]
PV_COLS = {"p-value_mState", "p-value_mRate", "p-value_mState_adj", "p-value_mRate_adj"}


def read_table(path: str) -> tuple[list[str], dict[tuple, dict[str, str]]]:
    rows: dict[tuple, dict[str, str]] = {}
    header: list[str] = COLS
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("#"):
                header = line[1:].split("\t")
                continue
            if not line or line.startswith("No significant"):
                continue
            f = line.split("\t")
            r = dict(zip(header, f, strict=False))
            rows[(r["SeqID"], int(r["refPos"]), r["refStrand"])] = r
    return header, rows


def _pv_close(a: str, b: str) -> bool:
    if a == b:
        return True
    try:
        x, y = float(a), float(b)
    except ValueError:
        return False
    if math.isnan(x) and math.isnan(y):
        return True
    # Perl computed 1 - CDF (absolute error ~1e-16); Python uses the exact survival function
    if abs(x - y) <= 5e-15:
        return True
    return abs(x - y) <= 1e-3 * max(abs(x), abs(y))


def compare_tables(perl_path: str, py_path: str, ignore: set[str] | None = None) -> list[str]:
    """Return a list of human readable differences."""
    ignore = set(ignore or ()) | {"candidateName"}
    _, a = read_table(perl_path)
    _, b = read_table(py_path)
    diffs = []
    for k in sorted(set(a) - set(b)):
        diffs.append(f"only in perl: {k}")
    for k in sorted(set(b) - set(a)):
        diffs.append(f"only in python: {k}")
    for k in sorted(set(a) & set(b)):
        ra, rb = a[k], b[k]
        tiny = any(_is_tiny(ra.get(c)) for c in ("p-value_mState",))
        for c, va in ra.items():
            if c in ignore:
                continue
            vb = rb.get(c)
            if c in PV_COLS:
                if not _pv_close(va, vb or ""):
                    diffs.append(f"{k} {c}: {va} != {vb}")
            elif c == "score":
                if tiny:
                    continue  # score depends on -log10(p) of a p-value Perl could not resolve
                if not _num_close(va, vb, 1e-3):
                    diffs.append(f"{k} {c}: {va} != {vb}")
            elif va != vb:
                diffs.append(f"{k} {c}: {va} != {vb}")
    return diffs


def _is_tiny(v: str | None) -> bool:
    try:
        return v is not None and float(v) < 1e-12
    except ValueError:
        return False


def _num_close(a: str, b: str | None, rel: float) -> bool:
    if a == b:
        return True
    try:
        x, y = float(a), float(b or "nan")
    except ValueError:
        return False
    return abs(x - y) <= rel * max(abs(x), abs(y), 1e-12)
