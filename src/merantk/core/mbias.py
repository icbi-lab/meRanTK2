"""Methylation bias (m-bias) statistics along the read and plots (replaces GD::Graph)."""

from __future__ import annotations

import logging

import numpy as np
from numba import njit

log = logging.getLogger("merantk.mbias")


class MBias:
    """Accumulates, per read position, the number of reads covering the position and the number
    of unconverted C (G for reverse reads / mates) for forward (0) and reverse (1) reads."""

    def __init__(self, min_qual: int = 30, qual_offset: int = 33, size: int = 256):
        self.min_qual = min_qual
        self.qual_offset = qual_offset
        self.reads = np.zeros((2, size), np.int64)
        self.c = np.zeros((2, size), np.int64)
        self.c_hq = np.zeros((2, size), np.int64)

    def _grow(self, n: int) -> None:
        if n > self.reads.shape[1]:
            pad = n - self.reads.shape[1] + 64
            self.reads = np.pad(self.reads, ((0, 0), (0, pad)))
            self.c = np.pad(self.c, ((0, 0), (0, pad)))
            self.c_hq = np.pad(self.c_hq, ((0, 0), (0, pad)))

    def add(self, read: bytes, qual: bytes, left_clip: int, right_clip: int, mate: int) -> None:
        """Add one original (unconverted, read orientation) read; clips are in read orientation."""
        n = len(read)
        self._grow(n)
        _add(np.frombuffer(read, np.uint8), np.frombuffer(qual, np.uint8), left_clip, right_clip, mate,
             self.qual_offset + self.min_qual, self.reads, self.c, self.c_hq)

    def merge(self, other: MBias) -> None:
        n = max(self.reads.shape[1], other.reads.shape[1])
        self._grow(n)
        other._grow(n)
        self.reads += other.reads
        self.c += other.c
        self.c_hq += other.c_hq

    def length(self, mate: int) -> int:
        nz = np.flatnonzero(self.reads[mate])
        return int(nz[-1] + 1) if nz.size else 0

    def ratios(self, mate: int) -> tuple[np.ndarray, np.ndarray]:
        n = self.length(mate)
        den = np.where(self.reads[mate, :n] != 0, self.reads[mate, :n], 1)
        return (np.round(self.c[mate, :n] / den * 100, 1), np.round(self.c_hq[mate, :n] / den * 100, 1))

    def threshold(self, mate: int) -> tuple[float, int, int]:
        """median + 2*MAD threshold and the suggested number of bases to ignore at 5'/3'."""
        r, _ = self.ratios(mate)
        if r.size == 0:
            return float("nan"), 0, 0
        med = float(np.median(r))
        mad = float(np.median(np.abs(r - med)))
        thr = med + 2 * mad
        below = r <= thr
        five = int(np.argmax(below)) if below.any() else -1
        three = int(np.argmax(below[::-1])) if below.any() else -1
        return thr, five, three

    def write_table(self, path: str, mate: int) -> None:
        r, rh = self.ratios(mate)
        with open(path, "w") as fh:
            fh.write("#position\treads\tC_count\tC_count_HQ\tm5C_ratio\tm5C_ratio_HQ\n")
            for i in range(r.size):
                fh.write(f"{i + 1}\t{self.reads[mate, i]}\t{self.c[mate, i]}\t{self.c_hq[mate, i]}\t"
                         f"{r[i]:.1f}\t{rh[i]:.1f}\n")

    def plot(self, path: str, mate: int, title_dir: str) -> bool:
        r, rh = self.ratios(mate)
        if r.size < 1:
            log.warning("No sufficient data for generating m-bias plot")
            return False
        try:
            import matplotlib

            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
        except ImportError:
            log.warning("matplotlib not installed, skipping m-bias plot %s", path)
            return False
        thr, five, three = self.threshold(mate)
        x = np.arange(1, r.size + 1)
        fig, ax = plt.subplots(figsize=(6.5, 3.0), dpi=100)
        ax.plot(x, r, color="#6daa3a", lw=1.5, label="m5C ratio")
        ax.plot(x, rh, color="#4d7296", lw=1.5, label=f"m5C ratio HQ (Q >= {self.min_qual})")
        ax.axhline(thr, color="#ff782a", lw=1.2, ls=":", label=f"threshold: {thr:g}")
        ax.set_title(f"Cytosine 5 methylation bias plot: {title_dir} reads", fontsize=10)
        ax.set_xlabel("Position in read", fontsize=9)
        ax.set_ylabel("methylation ratio [%]", fontsize=9)
        ax.set_xlim(1, max(2, r.size))
        ax.set_ylim(0, max(1.0, float(np.nanmax(r)) * 1.05))
        ax.tick_params(labelsize=8)
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7, loc="center left", bbox_to_anchor=(1.0, 0.5), frameon=False)
        ax.text(1.02, 0.02, f"5' ignore: {five}\n3' ignore: {three}", transform=ax.transAxes, fontsize=7,
                color="#9b9b9b")
        fig.tight_layout()
        fig.savefig(path)
        plt.close(fig)
        return True


@njit(cache=True)
def _add(read, qual, lclip, rclip, mate, qthr, reads, c, c_hq):
    n = read.shape[0]
    start = lclip
    end = n - 1 - rclip
    target = 67 if mate == 0 else 71  # 'C' / 'G'
    for i in range(start, end + 1):
        reads[mate, i] += 1
        if read[i] == target:
            c[mate, i] += 1
            if qual[i] >= qthr:
                c_hq[mate, i] += 1
