"""Tests of the statistics used by the revision analyses (workflows/rev.py)."""
import sys
from math import comb
from pathlib import Path

import numpy as np
from scipy import stats as sps

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflows"))
import rev  # noqa: E402


def test_all_splits_enumerates_every_combination():
    S = rev._all_splits(7, 3)
    assert S.shape == (comb(7, 3), 7)
    assert (S.sum(1) == 3).all()
    assert len({tuple(r) for r in S}) == len(S)


def test_wilcoxon_matches_scipy_with_ties():
    rng = np.random.default_rng(0)
    y = rng.poisson(2.0, size=(60, 4)).astype(float)                # many ties
    g = np.zeros(60, bool)
    g[:23] = True
    R, tie = rev._ranks(y)
    z = rev._wilcoxon_z(R[g].sum(0)[None, :], np.array([g.sum()]), len(y), tie)[0]
    p = 2 * sps.norm.sf(np.abs(z))
    ref = [sps.mannwhitneyu(y[g, j], y[~g, j], alternative="two-sided", method="asymptotic", use_continuity=False).pvalue for j in range(4)]
    assert np.allclose(p, ref, rtol=1e-6, atol=1e-9)


def test_welch_matches_scipy():
    rng = np.random.default_rng(1)
    a, b = rng.normal(0, 1, (4, 5)), rng.normal(0.5, 2, (9, 5))
    p = rev._welch(a.mean(0), a.var(0, ddof=1), 4, b.mean(0), b.var(0, ddof=1), 9)
    assert np.allclose(p, sps.ttest_ind(a, b, equal_var=False).pvalue)


def test_group_moments_and_bh_count():
    rng = np.random.default_rng(2)
    M = rng.normal(size=(6, 3))
    S = rev._all_splits(6, 2)
    m, v, k = rev._group_moments(S, M)
    i = 4
    sel = S[i].astype(bool)
    assert np.allclose(m[i], M[sel].mean(0)) and np.allclose(v[i], M[sel].var(0, ddof=1)) and k[i, 0] == 2
    P = np.array([[0.001, 0.02, 0.5, 0.9], [0.2, 0.3, 0.5, 0.9]])
    assert list(rev._bh_count(P, 0.05)) == [2, 0]
    assert np.allclose(rev._bh_q(P[0]), sps.false_discovery_control(P[0]))


def test_pooled_moments_equal_direct_computation():
    rng = np.random.default_rng(3)
    cells = rng.normal(size=(5, 30, 2))                             # clones x cells x genes
    m, v = cells.mean(1), cells.var(1, ddof=1)
    gm, var, n = rev._pooled(m, v, 30)
    flat = cells.reshape(-1, 2)
    assert n == 150 and np.allclose(gm, flat.mean(0)) and np.allclose(var, flat.var(0, ddof=1))


def test_matched_power_reads_the_roc_curve():
    p0 = np.linspace(0.001, 1, 1000)                                # uniform null p-values
    p1 = p0 / 4                                                     # four times as many small p-values
    power, thr = rev._matched(p0, p1, 0.05)
    assert abs(power - 0.20) < 0.01 and abs(thr - 0.05) < 0.005


def test_stratified_statistic_matches_a_direct_computation_and_is_calibrated():
    rng = np.random.default_rng(4)
    sec = np.repeat(np.array(["a", "b", "c"]), [40, 55, 30])
    lesion = np.concatenate([rng.integers(0, 3, 40), 3 + rng.integers(0, 3, 55), 6 + rng.integers(0, 2, 30)])
    Y = rng.poisson(1.5, size=(len(sec), 3)).astype(np.float32) + np.repeat([0.0, 5.0, -3.0], [40, 55, 30])[:, None]   # section shifts
    ids = np.arange(8)
    S = rev._all_splits(8, 3)
    z = rev._stratified_z(S, rev._strata(Y, lesion, sec, ids))
    i = 17
    grp = np.isin(lesion, ids[S[i].astype(bool)])
    T = V = 0.0
    for s in "abc":
        m = sec == s
        N, n1 = m.sum(), (grp & m).sum()
        r = sps.rankdata(Y[m], axis=0)
        tie = np.array([(np.unique(Y[m][:, j], return_counts=True)[1].astype(float) ** 3).sum() - N for j in range(3)])
        T = T + (r[grp[m]].sum(0) - n1 * (N + 1) / 2) / (N + 1)
        V = V + n1 * (N - n1) / 12 * ((N + 1) - tie / (N * (N - 1))) / (N + 1) ** 2
    assert np.allclose(z[i], T / np.sqrt(V))
    # spots carry no lesion effect here, so the rejection rate over all splits is near nominal despite the section shifts
    assert 0.02 < (2 * sps.norm.sf(np.abs(z)) < 0.05).mean() < 0.09
