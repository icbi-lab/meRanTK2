"""``merantk`` command line entry point."""

from __future__ import annotations

import argparse
import importlib
import logging
import sys

from .. import __version__
from .options import COMMON, _HelpFormatter, add_options

# subcommand -> (module with OPTS/run/DESCRIPTION, aliases)
TOOLS: dict[str, tuple[str, list[str]]] = {
    "call": ("merantk.call.cli", []),
    "compare": ("merantk.compare.cli", []),
    "joint": ("merantk.joint.cli", []),
    "annotate": ("merantk.annotate.cli", []),
    "t": ("merantk.align.cli_t", ["transcriptome"]),
    "gh": ("merantk.align.cli_gh", ["hisat2"]),
    "gs": ("merantk.align.cli_gs", ["star"]),
    "util": ("merantk.util.cli", []),
}


def setup_logging(debug: bool = False) -> None:
    logging.basicConfig(level=logging.DEBUG if debug else logging.INFO,
                        format="[%(asctime)s] %(levelname)s %(name)s: %(message)s", datefmt="%H:%M:%S",
                        stream=sys.stderr)


def build(legacy: bool = False) -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="merantk", description="meRanTK - RNA bisulfite sequencing toolkit",
                                formatter_class=_HelpFormatter)
    p.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    sub = p.add_subparsers(dest="tool", required=True, metavar="TOOL")
    for name, (mod, aliases) in TOOLS.items():
        try:
            m = importlib.import_module(mod)
        except ModuleNotFoundError as e:  # tool not (yet) available
            if e.name and e.name.startswith("merantk"):
                continue
            raise
        sp = sub.add_parser(name, aliases=aliases, help=m.DESCRIPTION, description=m.DESCRIPTION,
                            formatter_class=_HelpFormatter, allow_abbrev=False)
        if hasattr(m, "configure"):
            m.configure(sp, legacy=legacy)
        else:
            add_options(sp, m.OPTS + COMMON, legacy=legacy)
            sp.set_defaults(_run=m.run)
    return p


def main(argv: list[str] | None = None) -> int:
    args = build().parse_args(argv)
    setup_logging(getattr(args, "debug", False))
    try:
        return int(args._run(args) or 0)
    except Exception as e:  # noqa: BLE001
        if getattr(args, "debug", False):
            raise
        logging.getLogger("merantk").error("%s", e)
        return 1


if __name__ == "__main__":
    sys.exit(main())
