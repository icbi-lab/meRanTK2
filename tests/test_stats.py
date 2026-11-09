import math

import numpy as np
import pytest
from scipy import stats as sst

from merantk.core import stats as st


def test_wilson_matches_reference():
    lo, hi = st.wilson_ci95(np.array([0.863]), np.array([73]))
    # values printed by meRanCall.pl for the same input
    assert f"{lo[0]:.3f}" == "0.766"
    assert f"{hi[0]:.3f}" == "0.924"


def test_wilson_proportion_one():
    lo, hi = st.wilson_ci95(np.array([1.0]), np.array([63]))
    assert f"{lo[0]:.3f}" == "0.943" and f"{hi[0]:.3f}" == "1.000"


@pytest.mark.parametrize("a,b,c,d", [(5, 0, 0, 5), (3, 7, 10, 2), (0, 0, 4, 9), (12, 3, 1, 30), (1, 1, 1, 1)])
def test_fisher_matches_scipy(a, b, c, d):
    ours = st.fisher_two_sided([a], [b], [c], [d])[0]
    ref = sst.fisher_exact([[a, b], [c, d]], alternative="two-sided")[1]
    assert ours == pytest.approx(ref, rel=1e-9, abs=1e-15)


def test_binom_tails():
    assert st.binom_sf(3, 10, 0.2) == pytest.approx(1 - sst.binom.cdf(3, 10, 0.2))
    assert st.binom_upper(3, 10, 0.2) == pytest.approx(1 - sst.binom.cdf(2, 10, 0.2))


def test_max_false_cs():
    # with error interval 0 no false C is tolerated
    assert st.max_false_cs([0.5], [10], [5], 0.0)[0] == 0
    # ei 0.2 of coverage 10 allows 2 false Cs
    assert st.max_false_cs([0.5], [10], [5], 0.2)[0] == 2
    # never more than the number of methylated Cs
    assert st.max_false_cs([0.1], [10], [1], 0.9)[0] == 1


def test_bh_adjust_matches_definition():
    p = np.array([0.01, 0.04, 0.03, 0.2, 0.001])
    order, adj = st.bh_adjust(p)
    m = len(p)
    ranked = p[order]
    expected = [min(ranked[j] * m / (j + 1) for j in range(i, m)) for i in range(m)]
    assert np.allclose(adj, expected)
    assert list(order) == [4, 0, 2, 1, 3]


def test_cmh_against_scipy():
    tables = [(10, 5, 3, 12), (8, 4, 5, 9), (6, 6, 2, 10)]
    p = st.cmh_test(tables)
    from scipy.stats.contingency import association  # noqa: F401  (ensure scipy available)

    # reference implementation (with continuity correction)
    num = sum(a - (a + b) * (a + c) / (a + b + c + d) for a, b, c, d in tables)
    den = sum((a + b) * (a + c) * (b + d) * (c + d) / ((a + b + c + d) ** 3 - (a + b + c + d) ** 2)
              for a, b, c, d in tables)
    ref = sst.chi2.sf((abs(num) - 0.5) ** 2 / den, 1)
    assert p == pytest.approx(ref)


def test_cmh_degenerate_is_nan():
    assert math.isnan(st.cmh_test([(5, 0, 5, 0)]))


def test_fisher_combine():
    assert st.fisher_combine([0.05, 0.05]) == pytest.approx(sst.chi2.sf(-2 * 2 * math.log(0.05), 4))
    assert math.isnan(st.fisher_combine([0.1, float("nan")]))
