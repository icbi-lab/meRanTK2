"""Plot panels shared by ``merantk compare`` and ``merantk joint``."""

from __future__ import annotations

import numpy as np

from . import plots as P

COLOR_A = P.SERIES[1]  # group A (first group of the contrast): significant sites higher in A
COLOR_B = P.SERIES[0]  # group B
NO_NAME = {"", "-", ".", "NA", "NaN", "nan", "None"}


def scatter(ax, x, y, groups, xlabel: str, ylabel: str, heading: str, sub: str = "", legend_title: str = "") -> None:
    """Scatter of (mask, label, colour) groups, drawn in the given order; the legend counts each group."""
    for mask, label, col in groups:
        mask = np.asarray(mask, dtype=bool)
        ax.scatter(np.asarray(x)[mask], np.asarray(y)[mask], s=14 if col != P.NEUTRAL else 9, color=col,
                   alpha=0.6 if col == P.NEUTRAL else 0.9, linewidths=0, label=f"{label} ({int(mask.sum()):,})")
    ax.set_xlabel(xlabel, fontsize=8, color=P.INK2)
    ax.set_ylabel(ylabel, fontsize=8, color=P.INK2)
    P.title(ax, heading, sub)
    leg = ax.legend(fontsize=7.5, frameon=False, labelcolor=P.INK, title=legend_title or None, title_fontsize=7.5,
                    loc="upper left")
    if leg is not None and legend_title:
        leg.get_title().set_color(P.INK2)


def significance_groups(ok, sig, diff, label_sig: str, names: tuple[str, str] | None = None):
    """Groups for :func:`scatter`: not significant, then significant up / down (when ``names`` is
    given) or significant."""
    ok, sig, diff = np.asarray(ok, bool), np.asarray(sig, bool), np.asarray(diff)
    groups = [(ok & ~sig, "not significant", P.NEUTRAL)]
    del label_sig  # the criteria go to the legend title
    if names:
        groups.append((sig & (diff > 0), f"higher in {names[0]}", COLOR_A))
        groups.append((sig & (diff < 0), f"higher in {names[1]}", COLOR_B))
    else:
        groups.append((sig, "significant", COLOR_A))
    return groups


def pick_labels(names, sig, p, max_n: int = 15) -> dict[int, str]:
    """Index -> gene name of the most significant sites (one label per gene, unnamed sites skipped)."""
    if names is None:
        return {}
    sig = np.asarray(sig, bool)
    nlp = -np.log10(np.maximum(np.nan_to_num(np.asarray(p, float), nan=1.0), 1e-300))
    out: dict[int, str] = {}
    seen: set[str] = set()
    for i in np.argsort(-nlp, kind="stable"):
        if not sig[i]:
            continue
        nm = str(names[i])
        if nm in NO_NAME or nm in seen:
            continue
        seen.add(nm)
        out[int(i)] = nm
        if len(out) >= max_n:
            break
    return out


def label_points(ax, x, y, labels: dict[int, str], fontsize: float = 7) -> int:
    """Gene labels next to the points ``labels`` (index -> text) without overlapping each other, the points'
    neighbours' labels or the axes border; a label that finds no free place is left out. Returns the number
    drawn. Call after the data and the axis limits are final."""
    if not labels:
        return 0
    import math

    x, y = np.asarray(x, float), np.asarray(y, float)
    fig = ax.figure
    ax.set_xlim(ax.get_xlim())
    ax.set_ylim(ax.get_ylim())
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    area = ax.get_window_extent(rend).expanded(0.995, 0.995)
    placed: list = []
    leg = ax.get_legend()
    if leg is not None:
        placed.append(leg.get_window_extent(rend).expanded(1.05, 1.1))
    pts = ax.transData.transform(np.column_stack([x, y]))
    n = 0
    for i, txt in labels.items():
        if not np.isfinite(pts[i]).all():
            continue
        for r in (7, 14, 22, 32, 44, 58):
            done = False
            for ang in (45, 135, 0, 180, 90, 270, 315, 225):
                dx, dy = r * math.cos(math.radians(ang)), r * math.sin(math.radians(ang))
                ha = "left" if dx > 1 else "right" if dx < -1 else "center"
                va = "bottom" if dy > 1 else "top" if dy < -1 else "center"
                t = ax.annotate(txt, (x[i], y[i]), xytext=(dx, dy), textcoords="offset points", fontsize=fontsize,
                                color=P.INK, ha=ha, va=va, zorder=6,
                                arrowprops={"arrowstyle": "-", "color": P.INK2, "lw": 0.5, "shrinkA": 0,
                                            "shrinkB": 2})
                bb = t.get_window_extent(rend).expanded(1.2, 1.5)
                if area.contains(bb.x0, bb.y0) and area.contains(bb.x1, bb.y1) and \
                        not any(bb.overlaps(o) for o in placed):
                    placed.append(bb)
                    n += 1
                    done = True
                    break
                t.remove()
            if done:
                break
    return n


def volcano(ax, diff, p, groups, a: str, b: str, labels: dict[int, str] | None = None, title: str = "") -> None:
    nlp = -np.log10(np.maximum(np.nan_to_num(np.asarray(p, float), nan=1.0), 1e-300))
    scatter(ax, diff, nlp, groups, f"methylation rate {a} - {b}", "-log10 p-value", "Volcano plot", legend_title=title)
    label_points(ax, diff, nlp, labels or {})


def diff_vs_cov(ax, diff, total, groups, a: str, b: str, labels: dict[int, str] | None = None,
                title: str = "") -> None:
    x = np.log10(np.maximum(np.asarray(total, float), 1))
    scatter(ax, x, diff, groups, "log10 total coverage", f"methylation rate {a} - {b}", "Difference by coverage",
            legend_title=title)
    label_points(ax, x, diff, labels or {})
