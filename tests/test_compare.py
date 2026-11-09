"""Extended comparison: effect sizes, FDR over all tests, site classes, plots."""

import math

import numpy as np
import pytest
from test_misc import _calls

from merantk.compare.compare import CompareConfig, run_compare
from merantk.core import stats as st


def test_mh_odds_ratio_known():
    # two strata; hand computed: R = sum(a d / n), S = sum(b c / n)
    t = [(10, 20, 5, 30), (8, 12, 4, 25)]
    r = sum(a * d / (a + b + c + d) for a, b, c, d in t)
    s = sum(b * c / (a + b + c + d) for a, b, c, d in t)
    orr, lo, hi = st.mh_odds_ratio(t)
    assert orr == pytest.approx(r / s) and lo < orr < hi
    # stratum-wise equal odds ratios: Breslow-Day does not reject; very different ones do
    assert st.breslow_day([(20, 20, 10, 10), (40, 40, 20, 20)]) > 0.9
    assert st.breslow_day([(40, 5, 5, 40), (5, 40, 40, 5)]) < 1e-6
    assert math.isnan(st.breslow_day([(5, 5, 5, 5)]))


def test_newcombe():
    # Newcombe (1998), Table II, method 10: 56/70 - 48/80 = 0.2000 (0.0524, 0.3339); 9/10 - 3/10 (0.1705, 0.8090)
    d, lo, hi = st.newcombe_diff_ci(56, 70, 48, 80)
    assert (d, lo, hi) == pytest.approx((0.2, 0.0524, 0.3339), abs=1e-4)
    d, lo, hi = st.newcombe_diff_ci(9, 10, 3, 10)
    assert (lo, hi) == pytest.approx((0.1705, 0.8090), abs=1e-4)


def _two(tmp_path, n=3):
    rows_a = [("c1", p, 100, 60) for p in range(10, 40)] + [("c1", 100, 100, 50)]
    rows_b = [("c1", p, 100, 5) for p in range(10, 40)] + [("c1", 200, 100, 40)]
    fa, fb = [], []
    for i in range(n):
        _calls(tmp_path / f"a{i}.txt", rows_a)
        _calls(tmp_path / f"b{i}.txt", rows_b)
        fa.append(str(tmp_path / f"a{i}.txt"))
        fb.append(str(tmp_path / f"b{i}.txt"))
    return fa, fb


def _table(path):
    ls = open(path).read().splitlines()
    h = ls[0].lstrip("#").split("\t")
    return [dict(zip(h, ln.split("\t"), strict=True)) for ln in ls[1:]]


def test_extended_compare(tmp_path):
    fa, fb = _two(tmp_path)
    res = run_compare(CompareConfig(files_a=fa, files_b=fb, out_dir=str(tmp_path / "o"), min_rep=2))
    rows = _table(res["files"]["compare_table"])
    by = {int(r["refPos"]): r for r in rows}
    assert by[20]["class"] == "shared" and by[20]["significant"] == "1" and by[20]["direction"] == "up"
    assert float(by[20]["delta"]) == pytest.approx(0.55) and by[20]["rep_agree"] == "3"
    assert by[100]["class"] == "unique_to_A" and by[100]["padj"] == "NaN"  # no counts of B
    for k in ("compare_stats", "compare_hist", "compare_plot"):
        assert res["files"][k]
    assert res["extended"]["significant"] == 30 and res["extended"]["up"] == 30
    # legacy files unchanged in name and still written
    assert (tmp_path / "o" / "intersect_conditionA_conditionB.txt").exists()


def test_counts_tables_make_gained_sites_testable(tmp_path):
    fa, fb = _two(tmp_path)
    ca, cb = [], []
    for i in range(3):
        for tag, lst in (("a", ca), ("b", cb)):
            p = tmp_path / f"c{tag}{i}.txt"
            with open(p, "w") as fh:
                fh.write("#SeqID\trefPos\trefStrand\trefBase\tcov\tC_count\tconv_count\n")
                for pos in (100, 200):  # covered in both conditions; 200 is called in B only
                    fh.write(f"c1\t{pos}\t+\tC\t100\t{50 if (pos == 100) == (tag == 'a') else 2}\t0\n")
            lst.append(str(p))
    res = run_compare(CompareConfig(files_a=fa, files_b=fb, counts_a=ca, counts_b=cb, out_dir=str(tmp_path / "o")))
    by = {int(r["refPos"]): r for r in _table(res["files"]["compare_table"])}
    assert by[100]["class"] == "gained_in_A" and by[100]["p-value"] != "NaN"
    assert by[200]["class"] == "gained_in_B"
    assert float(by[100]["delta"]) == pytest.approx(0.48)


def test_fdr_over_all_tests_not_prefiltered(tmp_path):
    # many nominally significant but weak sites: BH over all tests is not more liberal than over the subset
    rng = np.random.default_rng(1)
    rows_a = [("c1", p, 50, int(rng.binomial(50, 0.30))) for p in range(1, 400)]
    rows_b = [("c1", p, 50, int(rng.binomial(50, 0.30))) for p in range(1, 400)]
    fa, fb = [], []
    for i in range(2):
        _calls(tmp_path / f"a{i}.txt", rows_a)
        _calls(tmp_path / f"b{i}.txt", rows_b)
        fa.append(str(tmp_path / f"a{i}.txt"))
        fb.append(str(tmp_path / f"b{i}.txt"))
    res = run_compare(CompareConfig(files_a=fa, files_b=fb, out_dir=str(tmp_path / "o"), min_delta=0.0))
    assert res["extended"]["significant"] <= res["extended"]["tested"] * 0.05 + 3
