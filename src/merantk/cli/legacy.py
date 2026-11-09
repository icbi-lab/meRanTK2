"""Entry points with the names and command line options of the original Perl tools.

``meRanCall -s x.bam -f ref.fa -gref -o out.txt -mBQ 30 ...`` keeps working; all modern
(``--min-base-qual``) spellings are accepted as well.
"""

from __future__ import annotations

import argparse
import importlib
import logging
import sys

from .. import __version__
from .main import setup_logging
from .options import COMMON, _HelpFormatter, add_options

LEGACY_VERSION_NOTE = "(Python reimplementation, legacy command line)"


def _run(tool: str, module: str, argv: list[str] | None) -> int:
    m = importlib.import_module(module)
    p = argparse.ArgumentParser(prog=tool, description=m.DESCRIPTION, formatter_class=_HelpFormatter,
                                allow_abbrev=False)
    p.add_argument("--version", "-version", action="version",
                   version=f"{tool} {__version__} {LEGACY_VERSION_NOTE}")
    p.add_argument("-man", "--man", action="help", help=argparse.SUPPRESS)
    if hasattr(m, "configure"):
        m.configure(p, legacy=True)
    else:
        add_options(p, m.OPTS + COMMON, legacy=True)
        p.set_defaults(_run=m.run)
    args = p.parse_args(argv)
    setup_logging(getattr(args, "debug", False))
    try:
        return int(args._run(args) or 0)
    except Exception as e:  # noqa: BLE001
        if getattr(args, "debug", False):
            raise
        logging.getLogger("merantk").error("%s", e)
        return 1


def meRanCall(argv: list[str] | None = None) -> int:  # noqa: N802
    return _run("meRanCall", "merantk.call.cli", argv)


def meRanCompare(argv: list[str] | None = None) -> int:  # noqa: N802
    return _run("meRanCompare", "merantk.compare.cli", argv)


def meRanAnnotate(argv: list[str] | None = None) -> int:  # noqa: N802
    return _run("meRanAnnotate", "merantk.annotate.cli", argv)


def meRanT(argv: list[str] | None = None) -> int:  # noqa: N802
    return _run("meRanT", "merantk.align.cli_t", argv)


def meRanGh(argv: list[str] | None = None) -> int:  # noqa: N802
    return _run("meRanGh", "merantk.align.cli_gh", argv)


def meRanGs(argv: list[str] | None = None) -> int:  # noqa: N802
    return _run("meRanGs", "merantk.align.cli_gs", argv)


if __name__ == "__main__":
    tool = sys.argv[1]
    sys.exit(globals()[tool](sys.argv[2:]))
