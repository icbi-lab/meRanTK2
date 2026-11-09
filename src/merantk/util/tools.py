"""Small helper tools (formerly util/estimateSizeFactors.pl and util/mkRefSeq2GeneMap.pl)."""

from __future__ import annotations

import re
import sys

import numpy as np

from ..core.io import open_text

_REFSEQ_RE = re.compile(r"^(XM|NM|NR|XR)_\d+\.\d+")


def size_factors(count_file: str, names: list[str]) -> dict[str, float]:
    """Library size factors with the median-of-ratios method (Anders & Huber 2010, eq. 5).

    Rows with a zero count in any sample are ignored (their geometric mean is 0)."""
    rows = []
    with open_text(count_file) as fh:
        for line in fh:
            if line.startswith(("#", "_")) or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")[1:1 + len(names)]
            rows.append([float(x) for x in f])
    if not rows:
        raise ValueError(f"no counts found in {count_file}")
    c = np.array(rows)
    if c.shape[1] != len(names):
        raise ValueError(f"{count_file} has {c.shape[1]} count columns but {len(names)} condition names were given")
    c = c[(c > 0).all(axis=1)]
    if c.shape[0] == 0:
        raise ValueError("no feature with non-zero counts in all samples")
    logc = np.log(c)
    ratios = logc - logc.mean(axis=1, keepdims=True)
    return {n: float(np.exp(np.median(ratios[:, j]))) for j, n in enumerate(names)}


def refseq_gene_map(fasta: str, out=None) -> int:
    """Write ``id<TAB>gene symbol<TAB>length`` for a RefSeq RNA FASTA file (old ``gi|..|ref|ID|`` or
    new ``>NM_x.y description (Gene), ...`` headers). Returns the number of records."""
    out = out or sys.stdout
    n = 0
    cur_id = None
    gene = "Unknown"
    length = 0

    def flush() -> None:
        nonlocal n
        if cur_id is not None and length > 0:
            out.write(f"{cur_id}\t{gene}\t{length}\n")
            n += 1

    with open_text(fasta) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                flush()
                cur_id = line[1:].split()[0] if line[1:].split() else ""
                gene = "Unknown"
                length = 0
                if line.startswith(">gi"):
                    f = line.split("|")
                    if len(f) < 5 or f[2] != "ref" or not _REFSEQ_RE.match(f[3]):
                        print(f"Skipping: unknown refSeq fasta header: {line}", file=sys.stderr)
                        cur_id = None
                        continue
                    m = re.search(r"\(([^()]+)\)[^()]*$", f[4])
                    if m:
                        gene = m.group(1)
                elif _REFSEQ_RE.match(line[1:]):
                    m = re.search(r"\(([^()]+)\),", line)
                    if m:
                        gene = m.group(1)
                else:
                    print(f"Skipping: unknown refSeq fasta header: {line}", file=sys.stderr)
                    cur_id = None
            elif cur_id is not None:
                length += len(line.strip())
    flush()
    return n
