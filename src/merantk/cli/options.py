"""Declarative option tables shared by the modern CLI and the legacy (Perl compatible) entry points.

Every tool declares its options once as a list of :class:`Opt`. ``build_parser`` turns such a
list into an :mod:`argparse` parser, either with the modern GNU style flags only or, for the
legacy entry points (``meRanCall`` & co.), additionally with every spelling the original
Getopt::Long based tools accepted (``-mBQ``, ``--minBaseQ``, ``-minBaseQ`` ...).
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass, field
from typing import Any


@dataclass
class Opt:
    dest: str
    flags: list[str]  # modern flags, e.g. ["-s", "--bam"]
    legacy: list[str] = field(default_factory=list)  # Perl option names without dashes
    help: str = ""
    type: Any = None
    default: Any = None
    action: str | None = None  # "store_true", "append", "count"
    choices: list[Any] | None = None
    required: bool = False
    metavar: str | None = None
    group: str | None = None


class _HelpFormatter(argparse.ArgumentDefaultsHelpFormatter, argparse.RawDescriptionHelpFormatter):
    pass


def add_options(parser: argparse.ArgumentParser, opts: list[Opt], legacy: bool = False) -> None:
    groups: dict[str, argparse._ArgumentGroup] = {}
    seen: set[str] = set()
    for o in opts:
        flags = list(o.flags)
        if legacy:
            for name in o.legacy:
                for f in (f"-{name}", f"--{name}"):
                    if f not in flags:
                        flags.append(f)
        flags = [f for f in flags if f not in seen]
        if not flags:
            continue
        seen.update(flags)
        target: Any = parser
        if o.group:
            if o.group not in groups:
                groups[o.group] = parser.add_argument_group(o.group)
            target = groups[o.group]
        kw: dict[str, Any] = {"dest": o.dest, "help": o.help or argparse.SUPPRESS}
        if o.action in ("store_true", "store_false", "count"):
            kw["action"] = o.action
            if o.default is not None:
                kw["default"] = o.default
        else:
            if o.action:
                kw["action"] = o.action
            if o.type is not None:
                kw["type"] = o.type
            kw["default"] = o.default
            if o.choices is not None:
                kw["choices"] = o.choices
            if o.metavar:
                kw["metavar"] = o.metavar
        if o.required:
            kw["required"] = True
        target.add_argument(*flags, **kw)


def build_parser(prog: str, description: str, opts: list[Opt], legacy: bool = False,
                 parser: argparse.ArgumentParser | None = None) -> argparse.ArgumentParser:
    if parser is None:
        parser = argparse.ArgumentParser(prog=prog, description=description,
                                         formatter_class=_HelpFormatter, allow_abbrev=False)
    add_options(parser, opts, legacy=legacy)
    return parser


COMMON = [
    Opt("debug", ["--debug"], ["debug", "d"], "Print debugging information.", action="store_true"),
]
