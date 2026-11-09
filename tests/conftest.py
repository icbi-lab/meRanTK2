import os
import random

import pysam
import pytest


def write_fasta(path, seqs):
    with open(path, "w") as fh:
        for name, s in seqs.items():
            fh.write(f">{name}\n")
            for i in range(0, len(s), 60):
                fh.write(s[i:i + 60] + "\n")
    pysam.faidx(path)


def write_bam(path, refs, reads):
    """reads: list of dicts with name, flag, ref, pos (0-based), cigar, seq, qual(int), tags, mate fields."""
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": n, "LN": ln} for n, ln in refs]}
    tmp = path + ".unsorted.bam"
    with pysam.AlignmentFile(tmp, "wb", header=header) as out:
        for r in reads:
            a = pysam.AlignedSegment(out.header)
            a.query_name = r["name"]
            a.flag = r.get("flag", 0)
            a.reference_name = r["ref"]
            a.reference_start = r["pos"]
            a.mapping_quality = 60
            a.cigarstring = r.get("cigar", f"{len(r['seq'])}M")
            a.query_sequence = r["seq"]
            a.query_qualities = pysam.qualitystring_to_array(chr(33 + r.get("qual", 40)) * len(r["seq"]))
            if "mpos" in r:
                a.next_reference_name = r["ref"]
                a.next_reference_start = r["mpos"]
            for k, v in r.get("tags", {}).items():
                a.set_tag(k, v)
            out.write(a)
    pysam.sort("-o", path, tmp)
    os.unlink(tmp)
    pysam.index(path)


@pytest.fixture
def rng():
    return random.Random(42)
