"""Sequence helpers: bisulfite conversion, reverse complement, FASTQ reading."""

from __future__ import annotations

import os
from collections.abc import Iterator
from dataclasses import dataclass

from .io import open_binary

_RC = bytes.maketrans(b"ACGTNacgtn", b"TGCANtgcan")
_RC_STR = str.maketrans("ACGTNacgtn", "TGCANtgcan")
C2T_READ = bytes.maketrans(b"C", b"T")
G2A_READ = bytes.maketrans(b"G", b"A")
C2T_REF = bytes.maketrans(b"Cc", b"Tt")
G2A_REF = bytes.maketrans(b"Gg", b"Aa")

FASTQ_SUFFIXES = (".fastq", ".fq", ".fastq.gz", ".fq.gz", ".fastq.gzip", ".fq.gzip")


def revcomp(seq: str) -> str:
    return seq.translate(_RC_STR)[::-1]


def revcomp_b(seq: bytes) -> bytes:
    return seq.translate(_RC)[::-1]


@dataclass(slots=True)
class FqRec:
    head: bytes  # header line without newline, including '@'
    seq: bytes  # upper case
    plus: bytes  # '+' line without newline
    qual: bytes

    def name(self) -> str:
        """Read name as reported in SAM files (no comment, no /1 or /2 suffix)."""
        return self.bname().decode()

    def bname(self) -> bytes:
        """:meth:`name` as bytes."""
        n = self.head[1:].split(None, 1)[0] if self.head else b""
        return n[:-2] if n.endswith((b"/1", b"/2")) else n

    def text(self) -> bytes:
        return b"%s\n%s\n%s\n%s\n" % (self.head, self.seq, self.plus, self.qual)

    def __reduce__(self):  # cheap pickling (records are sent to worker processes)
        return FqRec, (self.head, self.seq, self.plus, self.qual)


def fastq_basename(path: str) -> tuple[str, str]:
    """Split a FASTQ path into (name without suffix, suffix)."""
    base = os.path.basename(path)
    for suf in sorted(FASTQ_SUFFIXES, key=len, reverse=True):
        if base.endswith(suf):
            return base[: -len(suf)], suf
    raise ValueError(f"{path}: Unknown filetype! supported: {', '.join(FASTQ_SUFFIXES)}")


def read_fastq(path: str, limit: int = -1) -> Iterator[FqRec]:
    """Iterate FASTQ records (sequence upper-cased); ``limit`` < 0 reads all records."""
    fastq_basename(path)  # validates the suffix
    if limit == 0:
        return
    n = 0
    carry = b""
    with open_binary(path) as fh:
        # block wise reading: much faster than four readline() calls per record
        while True:
            blk = fh.read(1 << 22)
            data = carry + blk
            if not blk and data and not data.endswith(b"\n"):
                data += b"\n"
            if b"\r" in data:
                data = data.replace(b"\r\n", b"\n")
            lines = data.split(b"\n")
            tail = lines.pop()  # incomplete last line (b"" if the block ends with a newline)
            k = len(lines) - len(lines) % 4
            carry = b"\n".join(lines[k:] + [tail]) if k < len(lines) else tail
            it = iter(lines[:k])
            for h, s, p, q in zip(it, it, it, it, strict=True):
                if h[:1] != b"@" or p[:1] != b"+":
                    raise ValueError(f"{path}: Not in proper fastq format")
                yield FqRec(h, s.upper(), p, q)
                n += 1
                if n == limit:
                    return
            if not blk:
                if carry.strip():
                    raise ValueError(f"{path}: Not in proper fastq format (truncated record)")
                return


def illumina_passed(head: bytes) -> bool:
    """False if the Illumina (CASAVA >= 1.8) header flags the read as filtered (``1:Y:``)."""
    parts = head.split(None, 1)
    if len(parts) < 2:
        return True
    f = parts[1].split(b":")
    return not (len(f) >= 2 and f[0] in (b"1", b"2") and f[1] == b"Y")


def directionality_ok(seq: bytes, rev: bool) -> bool:
    """Heuristic of meRanTK: detect reads that are obviously not bisulfite converted in the
    expected direction (meRanT.pl:checkDirectionality)."""
    c, g, a, t = seq.count(b"C"), seq.count(b"G"), seq.count(b"A"), seq.count(b"T")
    if not rev:
        return not (c > g and a > g and c > t)
    return not (g > c and t > c and g > a)


def detect_qual_offset(path: str, max_reads: int = 10000) -> int:
    """33 or 64, 0 if undecidable (meRanT.pl:getQualityScoreOffset)."""
    for i, rec in enumerate(read_fastq(path)):
        for v in rec.qual:
            if v > 74:
                return 64
            if v < 59:
                return 33
        if i >= max_reads:
            break
    return 0


def convert_fasta(src: str, dst: str, table: bytes) -> None:
    """Write a bisulfite converted copy of a FASTA file (header lines untouched)."""
    with open_binary(src) as fi, open(dst, "wb") as fo:
        for line in fi:
            fo.write(line if line.startswith(b">") else line.translate(table))


ADAPTER_CORE = b"AGATCGGAAGAGC"  # shared start of the Illumina TruSeq read 1 / read 2 adapters


def c_fraction(files: list[str], max_reads: int = 100_000, max_bases: int = 50) -> tuple[float, int]:
    """C / (C + G) over (up to) ``max_reads`` reads of the given FASTQ files and the number of
    reads looked at. Bisulfite converted reads from the RNA (sense) strand are C depleted (close
    to 0), reads from the complementary strand are G depleted (close to 1).

    Only the first ``max_bases`` bases of a read, up to an Illumina adapter, are counted: the
    adapter is ligated after the conversion, and adapter read-through in untrimmed short-insert
    libraries otherwise pulls the fraction towards 0.5 (a real reverse stranded library gave 0.64
    on all bases and 0.99 with this rule)."""
    c = g = n = 0
    for f in files:
        for rec in read_fastq(f, max_reads - n):
            i = rec.seq.find(ADAPTER_CORE, 0, max_bases + len(ADAPTER_CORE))
            s = rec.seq[:min(i, max_bases) if i >= 0 else max_bases]
            c += s.count(b"C")
            g += s.count(b"G")
            n += 1
        if n >= max_reads:
            break
    return (c / (c + g) if c + g else float("nan")), n


SENSE_MAX = 0.3
ANTISENSE_MIN = 0.7


def classify_c_fraction(frac: float) -> str | None:
    """'sense', 'antisense' or None (unstranded / not bisulfite converted)."""
    if frac != frac:  # NaN
        return None
    if frac < SENSE_MAX:
        return "sense"
    if frac > ANTISENSE_MIN:
        return "antisense"
    return None
