"""BAM utilities: SAM -> sorted/indexed BAM and coverage bedGraph."""

from __future__ import annotations

import logging
import math
import os
import shutil
import subprocess
import tempfile

import numpy as np
import pysam

log = logging.getLogger("merantk.bam")

FILTER_FLAGS = 0x4 | 0x100 | 0x200 | 0x400


class SortedBamWriter:
    """Streams SAM records (text lines) into a coordinate sorted, indexed BAM file.

    No SAM file is written: records are piped into ``samtools sort`` (which spills compressed
    temporary BAM chunks to ``tmp_dir`` when its memory buffer is full). Without a samtools
    executable, pysam writes an unsorted temporary BAM that is sorted afterwards."""

    def __init__(self, path: str, header: list[str], threads: int = 1, tmp_dir: str | None = None,
                 memory: str = "768M"):
        self.path = path
        self.n = 0
        self._tmpdir = tempfile.mkdtemp(prefix="bamsort_", dir=tmp_dir or os.path.dirname(path) or ".")
        exe = shutil.which("samtools")
        hdr = "".join(header)
        if exe:
            self._proc: subprocess.Popen | None = subprocess.Popen(
                [exe, "sort", "-@", str(max(1, threads)), "-m", memory, "-T",
                 os.path.join(self._tmpdir, "chunk"), "-o", path, "-"],
                stdin=subprocess.PIPE, text=True, bufsize=1 << 20)
            assert self._proc.stdin is not None
            self._proc.stdin.write(hdr)
            self._out = None
        else:
            self._proc = None
            self._unsorted = os.path.join(self._tmpdir, "unsorted.bam")
            self._out = pysam.AlignmentFile(self._unsorted, "wb", text=hdr)
            self._threads = threads
            self._memory = memory

    def write(self, lines: list[str]) -> None:
        if not lines:
            return
        self.n += len(lines)
        if self._proc is not None:
            self._proc.stdin.write("".join(lines))  # type: ignore[union-attr]
        else:
            h = self._out.header  # type: ignore[union-attr]
            for ln in lines:
                self._out.write(pysam.AlignedSegment.fromstring(ln.rstrip("\n"), h))  # type: ignore[union-attr]

    def close(self) -> str:
        try:
            if self._proc is not None:
                self._proc.stdin.close()  # type: ignore[union-attr]
                if self._proc.wait() != 0:
                    raise RuntimeError(f"samtools sort failed for {self.path}")
            else:
                self._out.close()  # type: ignore[union-attr]
                pysam.sort("-@", str(max(1, self._threads)), "-m", self._memory, "-o", self.path,
                           self._unsorted, catch_stdout=False)
            pysam.index(self.path)
        finally:
            shutil.rmtree(self._tmpdir, ignore_errors=True)
        return self.path


def mapped_counts(bam_path: str) -> dict[str, int]:
    """Number of mapped records per reference (from the BAM index)."""
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        return {s.contig: s.mapped for s in bam.get_index_statistics()}


def sam_to_sorted_bam(sam: str, threads: int = 1, memory: str = "768M") -> str:
    """Convert ``x.sam`` into coordinate sorted and indexed ``x_sorted.bam``."""
    root = sam[:-4] if sam.endswith(".sam") else sam
    out = root + "_sorted.bam"
    log.info("Converting %s to sorted BAM %s", sam, out)
    pysam.sort("-@", str(max(1, threads)), "-m", memory, "-o", out, sam, catch_stdout=False)
    pysam.index(out)
    return out


def bedgraph(bam_path: str, out_path: str, min_cov: int = 1, scale: str = "") -> str:
    """Write a coverage bedGraph (reads counted over aligned bases, not over deletions or
    introns/ref-skips). ``scale`` may be '', 'log2' or 'log10'."""
    if scale not in ("", "log2", "log10"):
        raise ValueError(f"unknown bedGraph scaling {scale}")
    conv = {"": lambda v: str(int(v)),
            "log2": lambda v: f"{math.log2(v):.6g}" if v > 0 else "0",
            "log10": lambda v: f"{math.log10(v):.6g}" if v > 0 else "0"}[scale]
    counts = mapped_counts(bam_path)
    with pysam.AlignmentFile(bam_path, "rb") as bam, open(out_path, "w") as out:
        for contig, length in zip(bam.references, bam.lengths, strict=True):
            if counts.get(contig, 0) == 0:
                continue
            diff = np.zeros(length + 1, dtype=np.int32)
            any_read = False
            for r in bam.fetch(contig):
                if r.flag & FILTER_FLAGS:
                    continue
                any_read = True
                pos = r.reference_start
                for op, ln in r.cigartuples:
                    if op in (0, 7, 8):  # M = X (deletions are not counted, as samtools depth)
                        diff[pos] += 1
                        diff[pos + ln] -= 1
                        pos += ln
                    elif op in (2, 3):
                        pos += ln
            if not any_read:
                continue
            cov = np.cumsum(diff[:-1])
            change = np.flatnonzero(np.diff(cov)) + 1
            starts = np.concatenate(([0], change))
            ends = np.concatenate((change, [length]))
            vals = cov[starts]
            keep = vals >= min_cov
            for s, e, v in zip(starts[keep], ends[keep], vals[keep], strict=True):
                if v > 0:
                    out.write(f"{contig}\t{s}\t{e}\t{conv(v)}\n")
    return out_path
