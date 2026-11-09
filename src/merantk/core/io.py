"""Small I/O helpers."""

from __future__ import annotations

import gzip
import io
import os
from typing import IO


def ensure_dir(path: str) -> str:
    """Create ``path`` (and parents) if needed and check it is a writable directory."""
    path = path or "."
    if os.path.exists(path) and not os.path.isdir(path):
        raise OSError(f"{path} exists but is not a directory")
    os.makedirs(path, exist_ok=True)
    if not os.access(path, os.W_OK):
        raise OSError(f"{path} exists but is not writable")
    return path


def _is_gzip(path: str) -> bool:
    with open(path, "rb") as fh:
        return fh.read(2) == b"\x1f\x8b"


def open_text(path: str, mode: str = "r") -> IO[str]:
    """Open a (possibly gzip compressed) text file."""
    if "r" in mode:
        if _is_gzip(path):
            return io.TextIOWrapper(io.BufferedReader(gzip.open(path, "rb")))  # type: ignore[arg-type]
        return open(path)
    if path.endswith(".gz"):
        return gzip.open(path, "wt", compresslevel=6)
    return open(path, "w")


def open_binary(path: str) -> IO[bytes]:
    """Open a (possibly gzip compressed) file for binary reading. With ISA-L, decompression runs
    in a background thread (outside the GIL), off the reading thread."""
    if _is_gzip(path):
        try:
            from isal import igzip_threaded  # type: ignore

            return igzip_threaded.open(path, "rb", threads=1)  # type: ignore[return-value]
        except ImportError:
            return gzip.open(path, "rb")  # type: ignore[return-value]
    return open(path, "rb", buffering=1 << 20)


def open_gzip_writer(path: str, level: int = 4) -> IO[bytes]:
    """Binary gzip writer; with ISA-L, compression runs in background threads (outside the GIL)."""
    try:
        from isal import igzip_threaded  # type: ignore

        return igzip_threaded.open(path, "wb", compresslevel=min(level, 3), threads=2)  # type: ignore[return-value]
    except ImportError:
        return gzip.open(path, "wb", compresslevel=level)  # type: ignore[return-value]
