"""Unit tests for the core modules on synthetic data."""
import numpy as np
import pytest
from scipy.spatial import cKDTree

from spaceclones import clones as cl
from spaceclones import graph, nulls, stats


@pytest.fixture(scope="module")
def tissue():
    rng = np.random.default_rng(1)
    xy = rng.uniform(0, 60, size=(3000, 2))
    adj, unit = graph.delaunay_graph(xy)
    return xy, adj, unit, rng


def test_graph_is_symmetric_and_pruned(tissue):
    xy, adj, unit, _ = tissue
    assert (adj != adj.T).nnz == 0 and adj.diagonal().sum() == 0
    r, c = adj.nonzero()
    assert np.linalg.norm(xy[r] - xy[c], axis=1).max() <= 3 * unit + 1e-9
    assert 4 < adj.sum(1).mean() < 7


def test_fpp_clones_are_compact_and_scattered_are_not(tissue):
    xy, adj, unit, rng = tissue
    fpp = cl.gen_fpp(adj, 100, 20, rng)
    sc = cl.gen_scattered(len(xy), 100, 20, rng)
    assert all(len(c) == 100 and len(set(c.tolist())) == 100 for c in fpp)
    f = np.mean([cl.same_clone_frac(c, adj) for c in fpp])
    s = np.mean([cl.same_clone_frac(c, adj) for c in sc])
    assert f > 0.5 and s < 0.1
    g = cl.geometry(fpp[0], adj, xy, cl.cell_area(xy), rng=rng, n_mc=30)
    assert g["n_components"] == 1 and g["join_count_z"] > 5 and 0.8 < g["gyration_ratio"] < 2.0
    gs = cl.geometry(sc[0], adj, xy, cl.cell_area(xy), rng=rng, n_mc=30)
    assert gs["gyration_ratio"] > 3 and abs(gs["join_count_z"]) < 4


def test_transplant_preserves_size_and_shape(tissue):
    xy, adj, unit, rng = tissue
    src = cl.gen_fpp(adj, 80, 1, rng)[0]
    tpl = cl.make_template(xy[src], unit)
    out = cl.gen_transplant([tpl], xy, cKDTree(xy), unit, 10, rng)
    assert len(out) == 10 and all(len(c) == 80 and len(set(c.tolist())) == 80 for c in out)
    assert np.mean([cl.same_clone_frac(c, adj) for c in out]) > 0.4


def test_bh_matches_definition():
    p = np.array([[0.01, 0.04, 0.03, 0.5, np.nan]])
    q = stats.bh(p)[0]
    assert np.isnan(q[4]) and np.allclose(q[:4], [0.04, 0.04 * 4 / 3, 0.04 * 4 / 3, 0.5][:1] + [0.0533333, 0.0533333, 0.5], atol=1e-6)


def _null_data(rng, n=3000, g=12):
    counts = rng.poisson(3.0, size=(n, g)).astype(float)
    return stats.normalise(counts, counts.sum(1) + 50)


def test_tests_are_calibrated_on_scattered_labels(tissue):
    xy, adj, unit, rng = tissue
    Y = _null_data(rng)
    M = cl.indicator(cl.gen_scattered(len(xy), 100, 400, rng), len(xy))
    means, sizes = stats.clone_means(M, Y)
    R, ties = stats.rank_matrix(Y)
    reg = stats.SpatialRegression(xy, Y)
    for name, p in {"T1": stats.t1_wilcoxon(M, R, ties), "T2": stats.t2_permutation(means, sizes, Y, rng, 500),
                    "T2n": stats.t2_normal(means, sizes, Y), "T5": stats.t5_clone_unit(means), "T6": reg.test(M)}.items():
        fpr = np.nanmean(p < 0.05)
        assert 0.03 < fpr < 0.07, (name, fpr)


def test_tests_detect_a_real_effect(tissue):
    xy, adj, unit, rng = tissue
    Y = _null_data(rng)
    clone = cl.gen_fpp(adj, 100, 1, rng)[0]
    Y[clone, 0] += 0.5
    M = cl.indicator([clone], len(xy))
    means, sizes = stats.clone_means(M, Y)
    assert stats.t2_permutation(means, sizes, Y, rng, 500)[0, 0] < 0.01
    assert stats.SpatialRegression(xy, Y).test(M)[0, 0] < 0.01
    ref = nulls.n2_transplant(clone, xy, cKDTree(xy), unit, Y, rng, B=99)
    assert nulls.mc_two_sided(means[0], ref)[0] <= 0.02
    assert nulls.n4_matched_controls(clone, xy, cKDTree(xy), unit, Y, rng)[0] < 0.01
    pool = cl.gen_fpp(adj, 100, 99, rng)
    ref1 = nulls.n1_from_pool(nulls.reference_means(pool, Y), B=99)
    assert len(ref1) == 99 and nulls.mc_two_sided(means[0], ref1)[0] <= 0.02


def test_relocation_nulls_are_calibrated_when_the_clone_is_a_large_part_of_the_tissue():
    """A clone of 100 cells in a tissue of 600: reference clones must be allowed to overlap the observed clone.
    With a smooth spatial trend in expression, references restricted to the rest of the tissue reject far too often."""
    rng = np.random.default_rng(3)
    xy = rng.uniform(0, 25, size=(600, 2))
    adj, unit = graph.delaunay_graph(xy)
    tree = cKDTree(xy)
    Y = (np.sin(xy[:, :1] / 6.0) + np.cos(xy[:, 1:] / 5.0) + rng.normal(0, 1.0, size=(600, 40))).astype(np.float32)
    obs = cl.gen_fpp(adj, 100, 60, rng)
    pool = nulls.reference_means(cl.gen_fpp(adj, 100, 99, rng), Y)
    p1, p2 = [], []
    for c in obs:
        m = Y[c].mean(0, dtype=np.float64)
        p1.append(nulls.mc_two_sided(m, nulls.n1_from_pool(pool, B=99)))
        ref = nulls.n2_transplant(c, xy, tree, unit, Y, rng, B=99, max_placements=3000)
        if len(ref) >= 50:
            p2.append(nulls.mc_two_sided(m, ref))
    assert np.mean(np.vstack(p1) <= 0.05) < 0.10
    assert len(p2) >= 30 and np.mean(np.vstack(p2) <= 0.05) < 0.12


def test_scramble_statistics_under_null_and_effect(tissue):
    xy, adj, unit, rng = tissue
    Y = _null_data(rng)
    cs = [np.arange(i * 50, (i + 1) * 50) for i in range(10)]
    res = stats.t3_t4_scramble(Y, cs, rng, 200)
    assert res["p_t3"].min() > 0.001 and 0.7 < np.median(res["clone_score"]) < 1.4
    Y[cs[0], 3] += 1.0
    res = stats.t3_t4_scramble(Y, cs, rng, 200)
    assert res["p_t3"][3] < 0.02 and res["p_t4"][3] < 0.02


def _transplant_reference(template, xy, tree, unit, rng, rotate=True, max_far_frac=0.10, far=2.0, k=8, max_tries=50, forbidden=None):
    """The first, slower implementation of clones.transplant, kept to pin the behaviour of the faster one."""
    pts = np.asarray(template, dtype=float) * unit
    for _ in range(max_tries):
        q = pts
        if rotate:
            th = rng.uniform(0, 2 * np.pi)
            rot = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
            q = pts @ rot.T
            if rng.random() < 0.5:
                q = q * np.array([1.0, -1.0])
        q = q + xy[int(rng.integers(len(xy)))]
        d, nb = tree.query(q, k=k)
        if np.mean(d[:, 0] > far * unit) > max_far_frac:
            continue
        chosen, res, ok = set(), [], True
        for i in np.argsort(d[:, 0]):
            cand, kk = nb[i], k
            while True:
                free = [int(c) for c in cand if c < len(xy) and int(c) not in chosen]
                if free or kk >= min(len(xy), 512):
                    break
                kk = min(len(xy), kk * 4)
                cand = tree.query(q[i], k=kk)[1]
            if not free:
                ok = False
                break
            chosen.add(free[0])
            res.append(free[0])
        if ok and (forbidden is None or not forbidden[res].any()):
            return np.asarray(res)
    return None


def test_transplant_matches_reference_implementation():
    """Same random stream, same placements: with and without a forbidden mask, with and without rotation."""
    from scipy.spatial import cKDTree

    rng0 = np.random.default_rng(11)
    xy = rng0.uniform(0, 60, size=(1500, 2))
    xy = xy[(xy[:, 0] - 30) ** 2 + (xy[:, 1] - 30) ** 2 < 28 ** 2]          # a disc, so placements can hang over the edge
    adj, unit = graph.delaunay_graph(xy)
    tree = cKDTree(xy)
    clone = cl.gen_fpp(adj, 80, 1, rng0)[0]
    tpl = cl.make_template(xy[clone], unit)
    forb = np.zeros(len(xy), bool)
    forb[clone] = True
    for rotate in (True, False):
        for mask in (None, forb):
            a, b = np.random.default_rng(5), np.random.default_rng(5)
            for _ in range(40):
                x = cl.transplant(tpl, xy, tree, unit, a, rotate=rotate, forbidden=mask)
                y = _transplant_reference(tpl, xy, tree, unit, b, rotate=rotate, forbidden=mask)
                assert (x is None) == (y is None)
                if x is not None:
                    assert np.array_equal(x, y)
