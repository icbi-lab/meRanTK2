"""Regression tests against the outputs of the original Perl implementation.

The reference data is produced by ``scripts/make_golden.sh`` (needs the Perl toolkit and
its conda environment) into ``<repo>/golden/perl``. Run with ``pytest -m golden``.
"""

import os
import sys

import pytest

HERE = os.path.dirname(__file__)
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
GOLDEN = os.environ.get("MERANTK_GOLDEN", os.path.join(ROOT, "golden", "perl"))

pytestmark = [pytest.mark.golden,
              pytest.mark.skipif(not os.path.isdir(GOLDEN), reason="no golden data (run make_golden.sh)")]

sys.path.insert(0, HERE)
import run_call_golden  # noqa: E402


def test_meRanCall_matches_perl(capsys):
    # gene conversion rate, two-sided Fisher test and transcript-start context runs differ by
    # design (see docs/MIGRATION.md)
    bad = 0
    for name, *_ in run_call_golden.perl_calls(GOLDEN):
        if name.startswith(("laxgcr", "laxnocr")) or "_pe_call" in name or name == "tRNA_call":
            continue
        bad += run_call_golden.main(GOLDEN, only=name)
    out = capsys.readouterr().out
    assert bad == 0, out
