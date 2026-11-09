"""Sequence logos (matplotlib only): information content of a position frequency matrix with the
small-sample correction of Schneider et al. (1986); letters are drawn as glyph paths scaled to their
height."""

from __future__ import annotations

import math

import numpy as np

from . import plots as P

LETTERS = "ACGU"  # columns of the matrices: A, C, G, T (shown as U)
COLORS = {"A": P.SERIES[2], "C": P.SERIES[0], "G": P.SERIES[3], "U": P.SERIES[7]}


def information(counts: np.ndarray) -> np.ndarray:
    """Information content (bits) per position of a (positions x 4) count matrix, corrected for the
    small number of sequences e(n) = 3 / (2 ln 2 n); zero where there are no sequences."""
    counts = np.asarray(counts, dtype=np.float64)
    n = counts.sum(axis=1)
    f = np.divide(counts, n[:, None], out=np.zeros_like(counts), where=n[:, None] > 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        h = -np.where(f > 0, f * np.log2(f), 0.0).sum(axis=1)
    e = np.divide(3.0, 2.0 * math.log(2) * n, out=np.full(n.shape, np.inf), where=n > 0)
    return np.where(n > 0, np.maximum(2.0 - h - e, 0.0), 0.0)


def heights(counts: np.ndarray) -> np.ndarray:
    """Letter heights (bits): frequency x information content, (positions x 4)."""
    counts = np.asarray(counts, dtype=np.float64)
    n = counts.sum(axis=1)
    f = np.divide(counts, n[:, None], out=np.zeros_like(counts), where=n[:, None] > 0)
    return f * information(counts)[:, None]


def draw_logo(ax, counts: np.ndarray, offsets: list[int], heading: str = "Sequence logo", sub: str = "") -> None:
    from matplotlib.font_manager import FontProperties
    from matplotlib.patches import PathPatch
    from matplotlib.textpath import TextPath
    from matplotlib.transforms import Affine2D

    P.title(ax, heading, sub)
    h = heights(counts)
    prop = FontProperties(family="DejaVu Sans", weight="bold")
    paths = {}
    for ch in LETTERS:
        tp = TextPath((0, 0), ch, size=1, prop=prop)
        paths[ch] = (tp, tp.get_extents())
    for i, off in enumerate(offsets):
        y = 0.0
        for k in np.argsort(h[i]):  # the tallest letter on top
            ch, ht = LETTERS[k], h[i][k]
            if ht < 1e-3:
                continue
            tp, bb = paths[ch]
            tr = Affine2D().translate(-bb.x0, -bb.y0).scale(0.92 / bb.width, ht / bb.height).translate(off - 0.46, y)
            ax.add_patch(PathPatch(tr.transform_path(tp), facecolor=COLORS[ch], edgecolor="none"))
            y += ht
    ax.set_xlim(min(offsets) - 0.6, max(offsets) + 0.6)
    ax.set_ylim(0, 2.0)
    ax.set_xticks(offsets, [f"{o:+d}" if o else "0" for o in offsets])
    ax.set_ylabel("bits", fontsize=8, color=P.INK2)
    ax.set_xlabel("position relative to the m5C (RNA strand)", fontsize=8, color=P.INK2)
    ax.grid(axis="x", visible=False)
    for ch, col in COLORS.items():
        ax.scatter([], [], marker="s", s=28, color=col, label=ch)
    ax.legend(ncol=4, fontsize=7.5, frameon=False, labelcolor=P.INK, loc="upper left")


def write_pfm(path: str, counts: np.ndarray, offsets: list[int]) -> str:
    ic = information(counts)
    with open(path, "w") as fh:
        fh.write("position\tA\tC\tG\tU\tn\tbits\n")
        for i, off in enumerate(offsets):
            c = counts[i]
            fh.write(f"{off}\t" + "\t".join(str(int(x)) for x in c) + f"\t{int(c.sum())}\t{ic[i]:.4f}\n")
    return path
