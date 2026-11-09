"""Re-run every meRanCall invocation found in the golden Perl logs with the Python
implementation and compare the result tables.

    python tests/golden/run_call_golden.py [GOLDEN_DIR]
"""

from __future__ import annotations

import glob
import os
import re
import shlex
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(__file__))
from callcmp import compare_tables  # noqa: E402

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def perl_calls(golden: str):
    for log in sorted(glob.glob(os.path.join(golden, "*.log"))):
        with open(log) as fh:
            txt = fh.read()
        m = re.search(r'Command being timed: "(.*)"', txt)
        if not m or "meRanCall.pl" not in m.group(1):
            continue
        if "Exit status: 0" not in txt:
            continue
        yield os.path.basename(log)[:-4], shlex.split(m.group(1)), txt


def main(golden: str = os.path.join(ROOT, "golden", "perl"), only: str | None = None) -> int:
    pyres = os.path.join(ROOT, "golden", "py", "res")
    os.makedirs(pyres, exist_ok=True)
    bad = 0
    for name, cmd, perl_log in perl_calls(golden):
        if only and only not in name:
            continue
        args = cmd[2:]
        out_i = args.index("-o") + 1
        perl_out = args[out_i]
        args[out_i] = os.path.join(pyres, os.path.basename(perl_out))
        args += ["--legacy-binom", "--legacy-pileup"]
        t = time.time()
        r = subprocess.run(["meRanCall", *args], capture_output=True, text=True)
        dt = time.time() - t
        pt = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)", perl_log)
        if r.returncode != 0:
            print(f"FAIL {name}: exit {r.returncode}\n{r.stderr[-2000:]}")
            bad += 1
            continue
        ign = set()
        if "-sc" not in args:
            ign.add("seqContext")  # Perl wrote an empty column, Python the reference base
        diffs = compare_tables(perl_out, args[out_i], ign)
        # summary lines
        for key in ("Total analyzed Cs on reference", "Total Cs on reference covered",
                    "Total analyzed methylated Cs", "Total duplicate reads filtered"):
            pv = re.search(re.escape(key) + r".*:\t(\S+)", perl_log + _stdout(golden, name))
            yv = re.search(re.escape(key) + r".*:\t(\S+)", r.stdout)
            if pv and yv and pv.group(1) != yv.group(1):
                diffs.append(f"summary '{key}': perl {pv.group(1)} python {yv.group(1)}")
        status = "OK  " if not diffs else "DIFF"
        print(f"{status} {name}: perl {pt.group(1) if pt else '?'}  python {dt:.1f}s  diffs={len(diffs)}")
        for d in diffs[:15]:
            print("     ", d)
        bad += bool(diffs)
    return bad


def _stdout(golden: str, name: str) -> str:
    p = os.path.join(golden, name + ".stdout")
    return open(p).read() if os.path.exists(p) else ""


if __name__ == "__main__":
    sys.exit(main(*(sys.argv[1:2] or [os.path.join(ROOT, "golden", "perl")]),
                  only=sys.argv[2] if len(sys.argv) > 2 else None))
