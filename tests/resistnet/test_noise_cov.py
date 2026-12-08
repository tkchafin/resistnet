import os
import tempfile

import numpy as np
import pytest

import resistnet
from resistnet import noise_cov as nc
from resistnet import resist_dist as rd
from resistnet.resistance_network import ResistanceNetwork

DATA = os.path.join(os.path.dirname(resistnet.__file__), "data")
VARS = ["run_mm_cyr", "dor_pc_pva"]


@pytest.fixture(scope="module")
def net():
    with tempfile.TemporaryDirectory() as d:
        yield ResistanceNetwork(
            network=os.path.join(DATA, "nmt.network"),
            shapefile=os.path.join(DATA, "nmt.gpkg"),
            coords=os.path.join(DATA, "nmt.pointCoords.txt"),
            variables=VARS, inmat=os.path.join(DATA, "nmt.popGenDistMat.txt"),
            agg_opts={v: "ARITH" for v in VARS}, pop_agg="ARITH",
            reachid_col="HYRIV_ID", length_col="LENGTH_KM",
            out=os.path.join(d, "out"), verbose=False)


def _circuit(M, a, b):
    """resistance between demes a and b of the migration-rate graph M:
    ground b and solve for the potential at a under a unit current (the
    pseudo-inverse of the singular Laplacian is not reliable across
    LAPACK builds)"""
    L = np.diag(M.sum(1)) - M
    keep = np.arange(len(L)) != b
    x = np.linalg.solve(L[np.ix_(keep, keep)],
                        (np.arange(len(L)) == a)[keep].astype(float))
    return x[a - (a > b)]


@pytest.mark.parametrize("ell", [2.0, 7.0])
def test_deme_graph_resistance_is_the_models(net, ell):
    # resistance between two sites' demes = the model's resistance distance
    e = np.asarray(net.edge_resistances(
        [1, 1.0, 1, 2.0, 1, 0.5, 3, 1.5, 40.0]), float)
    b = nc.deme_graph(net, e, ell=ell)
    R = rd.effectiveResistanceMatrix(net._points_snapped, net._inc, e)
    R = np.asarray(R, float)
    sd = b["site_deme"]
    for i, j in [(0, 1), (2, 9), (4, 13)]:
        r = _circuit(b["M"], sd[i], sd[j])
        assert r == pytest.approx(R[i, j], rel=1e-6)


def test_sim_loci_matches_expected_times():
    # chain of 3 demes; one site at each end; ns = 2
    M = np.array([[0, 2.0, 0], [2.0, 0, 1.0], [0, 1.0, 0]])
    lam = 1.5
    T = nc.expected_T(M, lam)
    indptr, nbr, rate, outrate = nc.graph_csr(M)
    sd = np.array([0, 2], np.int64)
    W, B, _ = nc.sim_loci(indptr, nbr, rate, outrate, sd, 2, lam, 20000, 3)
    assert W[:, 0].mean() == pytest.approx(T[0, 0], rel=0.03)
    assert W[:, 1].mean() == pytest.approx(T[2, 2], rel=0.03)
    assert B[:, 0, 1].mean() / 4 == pytest.approx(T[0, 2], rel=0.03)


def test_calibrate_density(net):
    b = nc.deme_graph(net, ell=4.0)
    Nc = nc.calibrate_density(b["M"], b["site_deme"], 0.05)
    med = np.median(nc.expected_linfst(b["M"], b["site_deme"], Nc))
    assert med == pytest.approx(0.05, rel=0.01)


def test_simulated_cov(net):
    S, Nc = nc.simulated_cov(net, 0.05, loci=60, seed=1, ell=6.0)
    n = len(net._points_snapped)
    assert S.shape == (n * (n - 1) // 2,) * 2
    assert np.allclose(S, S.T)
    assert np.all(np.linalg.eigvalsh(S) > 0)
    assert Nc > 0


def _components(L=40, n=5, seed=2):
    rng = np.random.default_rng(seed)
    den = rng.uniform(0.5, 1.5, (L, n, n))
    num = den * rng.uniform(0.01, 0.2, (L, n, n))
    num = (num + num.transpose(0, 2, 1)) / 2
    den = (den + den.transpose(0, 2, 1)) / 2
    return num, den


def test_cov_from_components_jackknife():
    num, den = _components()
    S, full, lam = nc.cov_from_components(num, den)
    iu = np.triu_indices(5, 1)
    F = num.sum(0)[iu] / den.sum(0)[iu]
    assert np.allclose(full, F / (1 - F))
    # the jackknife variance of the first pair, before shrinkage
    a, t = num[:, 0, 1], den[:, 0, 1]
    loo = (a.sum() - a) / (t.sum() - t)
    loo = loo / (1 - loo)
    L = len(a)
    z = L * full[0] - (L - 1) * loo
    v = np.var(z) / L
    assert S[0, 0] == pytest.approx(v, rel=0.5)   # shrunk toward the mean
    assert 0 <= lam <= 1


def test_cov_from_components_blocks():
    num, den = _components(L=40)
    blocks = np.repeat(np.arange(20), 2)
    S1, f1, _ = nc.cov_from_components(num, den, blocks)
    S2, f2, _ = nc.cov_from_components(num.reshape(20, 2, 5, 5).sum(1),
                                       den.reshape(20, 2, 5, 5).sum(1))
    assert np.allclose(f1, f2)
    assert np.allclose(S1, S2)


def test_locus_cov_follows_site_order():
    num, den = _components()
    pops = ["a", "b", "c", "d", "e"]
    comp = dict(pops=pops, num=num, den=den, blocks=None)
    S1, f1, _ = nc.locus_cov(comp, pops)
    order = ["c", "a", "e", "b", "d"]
    S2, f2, _ = nc.locus_cov(comp, order)
    # the pair (c, a) in the new order is the pair (a, c) in the old
    iu1 = list(zip(*np.triu_indices(5, 1)))
    iu2 = list(zip(*np.triu_indices(5, 1)))
    ix = {}
    for k, (i, j) in enumerate(iu2):
        p, q = sorted((pops.index(order[i]), pops.index(order[j])))
        ix[k] = iu1.index((p, q))
    perm = [ix[k] for k in range(len(iu2))]
    assert np.allclose(f2, f1[perm])
    assert np.allclose(S2, S1[np.ix_(perm, perm)])
    with pytest.raises(ValueError):
        nc.locus_cov(comp, pops + ["z"])


def test_read_components(tmp_path):
    num, den = _components()
    f = tmp_path / "x.locusComponents.npz"
    np.savez(f, pops=np.array(list("abcde")), num=num, den=den,
             blocks=np.array(["L1"] * 40))
    c = nc.read_components(str(f))
    assert c["pops"] == list("abcde")
    assert c["num"].shape == (40, 5, 5)
    # a single block means a plain jackknife over loci
    S1, _, _ = nc.locus_cov(c, list("abcde"))
    S2, _, _ = nc.cov_from_components(num, den)
    assert np.allclose(S1, S2)


def test_simulated_cov_processes(net):
    # loci split between processes: a valid S at the same density
    S1, Nc1 = nc.simulated_cov(net, 0.05, loci=100, seed=1, ell=6.0)
    S2, Nc2 = nc.simulated_cov(net, 0.05, loci=100, seed=1, ell=6.0,
                               procs=2)
    assert Nc1 == pytest.approx(Nc2)
    assert S2.shape == S1.shape and np.all(np.linalg.eigvalsh(S2) > 0)
    d1, d2 = np.sqrt(np.diag(S1)), np.sqrt(np.diag(S2))
    assert np.corrcoef(d1, d2)[0, 1] > 0.5
