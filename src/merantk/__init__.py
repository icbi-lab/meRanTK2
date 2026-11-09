"""meRanTK - RNA bisulfite (m5C) and Aza-IP sequencing analysis toolkit (Python implementation)."""

import os as _os
import tempfile as _tempfile

__version__ = "2.0.0rc1"

# numba caches compiled kernels next to the sources; in read-only installs (containers, shared
# environments) use a per-user directory in TMPDIR instead (must be set before numba is imported)
if "NUMBA_CACHE_DIR" not in _os.environ and not _os.access(_os.path.dirname(__file__), _os.W_OK):
    _os.environ["NUMBA_CACHE_DIR"] = _os.path.join(_tempfile.gettempdir(), f"merantk-numba-{_os.getuid()}")
