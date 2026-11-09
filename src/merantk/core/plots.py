"""Summary plots of the aligners and the caller (matplotlib, Agg backend) and the histogram tables
behind them (``<name>_hist.tsv``: histogram, x, y; read by the MultiQC conversion of the pipeline).

Colours: a fixed categorical order (colour-blind checked), light surface, recessive grid; every
segment is also named in a legend and large segments carry a direct label."""

from __future__ import annotations

import logging
from collections.abc import Sequence

import numpy as np

log = logging.getLogger("merantk.plots")

SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
NEUTRAL = "#a3a29c"  # "not aligned", "other": no categorical slot
SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK2 = "#52514e"
GRID = "#e4e3df"


def pyplot():
    """matplotlib.pyplot with the Agg backend, or None if matplotlib is not installed."""
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:  # pragma: no cover - matplotlib is a dependency
        log.warning("matplotlib not installed, no plots")
        return None
    return plt


def figure(plt, mosaic: list[list[str]], title: str, size: tuple[float, float], heights: list[float]):
    """Figure with named panels (``plt.subplot_mosaic``), constrained layout."""
    fig, axes = plt.subplot_mosaic(mosaic, figsize=size, dpi=110, layout="constrained",
                                   gridspec_kw={"height_ratios": heights})
    fig.patch.set_facecolor(SURFACE)
    fig.get_layout_engine().set(h_pad=0.12, w_pad=0.1)
    fig.suptitle(title, fontsize=11, color=INK, x=0.01, ha="left", fontweight="bold")
    for ax in axes.values():
        style(ax)
    return fig, axes


def style(ax) -> None:
    ax.set_facecolor(SURFACE)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(GRID)
    ax.tick_params(colors=INK2, labelsize=8, length=0)
    ax.grid(color=GRID, lw=0.8)
    ax.set_axisbelow(True)


def title(ax, text: str, sub: str = "") -> None:
    ax.set_title(text, fontsize=9.5, color=INK, loc="left", pad=14 if sub else 6)
    if sub:
        ax.text(0, 1.02, sub, transform=ax.transAxes, fontsize=7.5, color=INK2, va="bottom")


def empty(ax, text: str) -> None:
    ax.grid(False)
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    ax.text(0.5, 0.5, text, ha="center", va="center", fontsize=8.5, color=INK2, transform=ax.transAxes)


def fmt_n(v: float) -> str:
    v = float(v)
    for div, suf in ((1e9, " G"), (1e6, " M"), (1e3, " k")):
        if abs(v) >= div:
            return f"{v / div:.1f}{suf}"
    return f"{v:g}"


def stacked_share(ax, parts: Sequence[tuple[str, float, str]], heading: str, unit: str, ncol: int = 3) -> None:
    """One 100 % horizontal bar of (label, value, colour) parts; the legend names every part with
    its value and share, segments >= 6 % carry their share as a direct label."""
    tot = float(sum(v for _, v, _ in parts))
    title(ax, heading, f"{fmt_n(tot)} {unit}")
    ax.grid(False)
    ax.set_yticks([])
    ax.set_xlim(0, 100)
    ax.set_ylim(-0.5, 0.5)
    ax.xaxis.set_major_formatter(lambda x, _: f"{x:.0f}%")
    if tot <= 0:
        empty(ax, "no data")
        return
    left = 0.0
    handles = []
    for label, v, col in parts:
        w = 100.0 * v / tot
        h = ax.barh(0, w, left=left, height=0.8, color=col, edgecolor=SURFACE, linewidth=2,
                    label=f"{label}: {fmt_n(v)} ({w:.1f}%)")
        handles.append(h)
        if w >= 6:
            ax.text(left + w / 2, 0, f"{w:.0f}%", ha="center", va="center", fontsize=8, color="white",
                    fontweight="bold")
        left += w
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(0, -0.3), ncol=ncol, frameon=False,
              fontsize=7.5, labelcolor=INK, handlelength=1, columnspacing=1.5)


def hbars(ax, items: Sequence[tuple[str, float]], heading: str, sub: str = "", pct: bool = True,
          color: str = SERIES[0]) -> None:
    """Horizontal bars, one per item (top to bottom), value labelled at the bar end."""
    title(ax, heading, sub)
    if not items:
        empty(ax, "no data")
        return
    y = np.arange(len(items))[::-1]
    vals = [v for _, v in items]
    ax.barh(y, vals, height=0.6, color=color)
    ax.set_yticks(y, [k for k, _ in items], fontsize=8, color=INK)
    ax.grid(axis="y", visible=False)
    top = max(vals + [1e-9])
    ax.set_xlim(0, (100 if pct and top > 60 else top) * 1.18)
    for yy, v in zip(y, vals, strict=True):
        ax.text(v + top * 0.015, yy, f"{v:.1f}%" if pct else fmt_n(v), va="center", fontsize=7.5, color=INK2)
    if pct:
        ax.xaxis.set_major_formatter(lambda x, _: f"{x:.0f}%")


def save(fig, path: str) -> str:
    fig.savefig(path, facecolor=SURFACE)
    import matplotlib.pyplot as plt

    plt.close(fig)
    return path


def write_hist(path: str, hists: dict[str, Sequence[tuple[float | str, float]]]) -> str:
    """Write histograms as a long TSV table (histogram, x, y)."""
    with open(path, "w") as fh:
        fh.write("histogram\tx\ty\n")
        for name, rows in hists.items():
            for x, y in rows:
                fh.write(f"{name}\t{x}\t{y}\n")
    return path
