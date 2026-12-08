import os
import tempfile

import numpy as np
import pytest

import resistnet
from resistnet import network_likelihood as nl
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


SPEC = {"dor_pc_pva": (1.0, 3, 2.0), "run_mm_cyr": (0.4, 1, 1.5)}


def test_scorer_matches_mlpe_edge(net):
    sc = nl.Scorer(net)
    ind = sc.ind(SPEC, 25.0)
    _, ref = rd.parsePairwise(net._points_snapped, net._inc,
                              net.edge_resistances(ind), net._gendist,
                              edge=True)
    a_ref = -float(ref["aic"].iloc[0]) + 2 * net.surface_parameters(ind)
    assert sc.aic(SPEC, 25.0, full=True) == pytest.approx(a_ref, abs=0.02)


def test_scorer_distance(net):
    sc = nl.Scorer(net)
    _, ref = rd.parsePairwise(net._points_snapped, net._inc,
                              sc.lengths, net._gendist, edge=True)
    assert sc.aic({}, 1.0, full=True) == pytest.approx(
        -float(ref["aic"].iloc[0]), abs=0.02)


@pytest.mark.parametrize("c", [1.0, 0.003])
def test_cov_scorer_identity_is_reach_scorer(net, c):
    n = len(nl.Scorer(net).y)
    a0 = nl.Scorer(net).aic(SPEC, 25.0, full=True)
    a1 = nl.ScorerCov(net, c * np.eye(n)).aic(SPEC, 25.0, full=True)
    assert a1 == pytest.approx(a0, abs=1e-6)


def test_cov_scorer_whitening(net):
    # with S, the likelihood equals the reach scorer's on whitened data
    # plus the log-determinant of S (scaled to mean variance 1)
    rng = np.random.default_rng(1)
    n = len(nl.Scorer(net).y)
    Q = rng.normal(size=(n, n))
    S = Q @ Q.T / n + np.eye(n)
    sc = nl.ScorerCov(net, S)
    e = np.asarray(net.edge_resistances(sc.ind(SPEC, 25.0)), float)
    ll = sc.llf(e, full=True)
    Sn = S / np.mean(np.diag(S))
    assert np.isfinite(ll)
    assert sc.half_logdet == pytest.approx(
        0.5 * np.linalg.slogdet(Sn)[1], rel=1e-9)


def test_fixed_resistance(net):
    # K fixed: the model uses it whatever K is asked for, and the AIC
    # counts one parameter fewer
    a_free = nl.Scorer(net).aic(SPEC, 30.0, full=True)
    old = net.fix_resist
    try:
        net.fix_resist = 30.0
        sc2 = nl.Scorer(net)
        assert sc2.ind(SPEC, 999.0)[-1] == 30.0
        assert sc2.aic(SPEC, 999.0, full=True) == pytest.approx(
            a_free - 2, abs=1e-6)
    finally:
        net.fix_resist = old


def test_make_scorer(net):
    sc, info = nl.make_scorer(net, "reach")
    assert isinstance(sc, nl.Scorer) and info["likelihood"] == "reach"
    with pytest.raises(ValueError):
        nl.make_scorer(net, "locus")
    with pytest.raises(ValueError):
        nl.make_scorer(net, "nonsense")
