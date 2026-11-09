"""Summary tables: printed aligned and written as TSV (section, metric, value, percent)."""

from __future__ import annotations

from typing import Any


class Report:
    """Rows of a summary: printed as an aligned table and written as TSV (section, metric, value,
    percent) for MultiQC or spreadsheets."""

    def __init__(self, title: str):
        self.title = title
        self.rows: list[tuple[str, str, Any, float | None, int]] = []  # section, metric, value, pct, indent
        self._section = ""

    def section(self, name: str) -> None:
        self._section = name

    def add(self, metric: str, value: Any, of: float | None = None, indent: int = 0) -> None:
        pct = (100.0 * value / of) if of else None
        self.rows.append((self._section, metric, value, pct, indent))

    @staticmethod
    def _fmt(v: Any) -> str:
        if isinstance(v, float):
            return f"{v:.3f}" if abs(v) < 100 else f"{v:,.1f}"
        if isinstance(v, int):
            return f"{v:,}"
        return str(v)

    def text(self) -> str:
        num = [r for r in self.rows if not isinstance(r[2], str)]
        w = max([len(r[1]) + 2 * r[4] for r in num] + [24]) + 2
        vw = max([len(self._fmt(r[2])) for r in num] + [5])
        out = ["", self.title, "=" * len(self.title)]
        sec = None
        for s, m, v, p, ind in self.rows:
            if s != sec:
                out += ["", s]
                sec = s
            if isinstance(v, str):  # text values are not aligned with the numbers
                out.append(f"  {'  ' * ind}{m + ':':<{w - 2 * ind}}{v}")
                continue
            pct = f"  ({p:6.2f}%)" if p is not None else ""
            out.append(f"  {'  ' * ind}{m:<{w - 2 * ind}}{self._fmt(v):>{vw}}{pct}")
        return "\n".join(out) + "\n"

    def write_tsv(self, path: str) -> str:
        with open(path, "w") as fh:
            fh.write("section\tmetric\tvalue\tpercent\n")
            for s, m, v, p, _ in self.rows:
                fh.write(f"{s}\t{m}\t{v}\t{'' if p is None else f'{p:.4f}'}\n")
        return path
