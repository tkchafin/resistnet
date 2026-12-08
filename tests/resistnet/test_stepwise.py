import json
import os
import tempfile

import numpy as np
import pandas as pd
import pytest

import resistnet
from resistnet import network_likelihood as nl
from resistnet import stepwise as sw
from resistnet.resistance_network import ResistanceNetwork

DATA = os.path.join(os.path.dirname(resistnet.__file__), "data")


class FakeScorer:
    """AIC with a known answer: each variable's own gain (when its
    transform is the preferred one; 0 otherwise), and a quadratic optimum
    in log weight, log shape and log K"""

    def __init__(self, gains, best_t, corr_seed=0):
        self.gains, self.best_t = gains, best_t
        self.cols = list(gains)
        rng = np.random.default_rng(corr_seed)

        class Net:
            pass
        self.net = Net()
        self.net._predictors = pd.DataFrame(
            rng.normal(size=(50, len(self.cols))), columns=self.cols)
        self.th = np.zeros(2)
        self.fixed = None
        self.nev = 0

    def aic(self, spec, K, full=False):
        self.nev += 1
        a = 100.0 + (np.log(K) - np.log(20.0)) ** 2 if spec else 100.0
        for v, (w, t, s) in spec.items():
            if t == self.best_t[v]:
                a -= self.gains[v]
            a += (np.log(s) - np.log(3.0)) ** 2
        return a

    def variance_parameters(self):
        return dict(tau=0.1, eta=0.01)


def test_select_threshold():
    sc = FakeScorer({"a": 20.0, "b": 4.0, "c": 1.0, "d": 0.0},
                    {"a": 2, "b": 5, "c": 1, "d": 0})
    r6 = sw.select(sc, {"c": (1.0, 0, 1.5), "d": (0.5, 3, 2.0)}, 5.0,
                   thr=6.0, log=lambda s: None)
    assert r6["model"].vars() == ("a",)
    assert r6["model"].spec["a"][1] == 2           # transform re-chosen
    assert r6["drop_costs"]["a"] == pytest.approx(20.0, abs=0.1)
    sc = FakeScorer({"a": 20.0, "b": 4.0, "c": 1.0, "d": 0.0},
                    {"a": 2, "b": 5, "c": 1, "d": 0})
    r2 = sw.select(sc, {}, 1.0, thr=2.0, log=lambda s: None)
    assert r2["model"].vars() == ("a", "b")
    assert list(r2["ends"]) == ["distance"]


def test_criterion_and_model_dump():
    m = sw.Model({"x": (0.5, 3, 2.0)}, 12.0, -100.0)
    assert sw.criterion(m, 6.0) == -94.0
    d = m.dump()
    assert d["vars"] == ["x"] and d["spec"]["x"] == [0.5, 3, 2.0]


def test_start_model(tmp_path):
    f = tmp_path / "x.HallOfFame.tsv"
    pd.DataFrame([{"fitness": 1.0, "run_mm_cyr": 1, "run_mm_cyr_weight": 0.5,
                   "run_mm_cyr_trans": 2, "run_mm_cyr_shape": 3.0,
                   "dor_pc_pva": 0, "dor_pc_pva_weight": "-",
                   "dor_pc_pva_trans": "-", "dor_pc_pva_shape": "-",
                   "max_resistance": 12.5}]).to_csv(f, sep="\t", index=False)
    spec, k = sw.start_model(str(f), ["run_mm_cyr", "dor_pc_pva"])
    assert spec == {"run_mm_cyr": (0.5, 2, 3.0)} and k == 12.5


@pytest.fixture(scope="module")
def net():
    """the bundled network with one candidate variable and distances
    simulated under it (resistance distance plus noise along the reaches
    and per pair)"""
    V = ["dor_pc_pva"]
    with tempfile.TemporaryDirectory() as d:
        n = ResistanceNetwork(
            network=os.path.join(DATA, "nmt.network"),
            shapefile=os.path.join(DATA, "nmt.gpkg"),
            coords=os.path.join(DATA, "nmt.pointCoords.txt"),
            variables=V, inmat=os.path.join(DATA, "nmt.popGenDistMat.txt"),
            agg_opts={v: "ARITH" for v in V}, pop_agg="ARITH",
            reachid_col="HYRIV_ID", length_col="LENGTH_KM",
            out=os.path.join(d, "out"), verbose=False)
        sc = nl.Scorer(n)
        e = np.asarray(n.edge_resistances(
            sc.ind({"dor_pc_pva": (1.0, 3, 2.0)}, 30.0)), float)
        rng = np.random.default_rng(4)
        A = np.asarray(n._inc, float)
        x = A @ e
        u = rng.normal(0, 1, len(e)) * np.sqrt(e / e.mean())
        y = x / x.mean() * 0.05 + 0.0005 * (A @ u) \
            + rng.normal(0, 0.0005, len(x))
        npop = n._gendist.shape[0]
        Y = np.zeros((npop, npop))
        Y[np.triu_indices(npop, 1)] = y
        n._gendist = Y + Y.T
        yield n


def test_run_selection_outputs(net, tmp_path):
    prefix = str(tmp_path / "x")
    pd.DataFrame([{"fitness": 1.0, "max_resistance": 10.0, "dor_pc_pva": 1,
                   "dor_pc_pva_weight": 1.0, "dor_pc_pva_trans": 1,
                   "dor_pc_pva_shape": 2.0}]).to_csv(
        f"{prefix}.HallOfFame.tsv", sep="\t", index=False)
    res = sw.run_selection(net, prefix, likelihood="reach", thr=6.0,
                           verbose=False)
    assert res["model"].vars() == ("dor_pc_pva",)
    assert res["drop_costs"]["dor_pc_pva"] > 6
    out = json.load(open(f"{prefix}.selection.json"))
    assert out["selected"] == ["dor_pc_pva"]
    assert out["likelihood"] == "reach"
    tab = pd.read_csv(f"{prefix}.selected.tsv", sep="\t")
    assert list(tab["variable"]) == ["dor_pc_pva"]
    er = pd.read_csv(f"{prefix}.selected.edgeResistance.tsv", sep="\t")
    assert len(er) == len(net._predictors)
    assert er["resistance"].min() > 0
    assert os.path.getsize(f"{prefix}.selection.log") > 0


def test_run_selection_skips_fixed_shapes(net, tmp_path):
    net.fixShape = True
    try:
        assert sw.run_selection(net, str(tmp_path / "x")) is None
    finally:
        net.fixShape = False


def test_cli_selection(tmp_path):
    # runResistnet.py with the default likelihood (simulated): the TPE
    # search, then the selection's outputs in the resistance folder
    import subprocess
    import sys
    script = os.path.join(os.path.dirname(__file__), "..", "..", "scripts",
                          "runResistnet.py")
    out = str(tmp_path / "run" / "nmt")
    p = subprocess.run(
        [sys.executable, script, "-n", os.path.join(DATA, "nmt.network"),
         "-c", os.path.join(DATA, "nmt.pointCoords.txt"),
         "-g", os.path.join(DATA, "nmt.popGenDistMat.txt"),
         "--vars", "dor_pc_pva", "-i", "3", "-r", "1", "-S", "2", "-t", "1",
         "--seed", "1", "--sim_loci", "60", "-o", out],
        capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-2000:]
    prefix = os.path.join(out, "resistance", "nmt")
    sel = json.load(open(f"{prefix}.selection.json"))
    assert sel["likelihood"] == "simulated"
    assert sel["simulated_loci"] == 60 and sel["density"] > 0
    assert set(sel["selected"]) <= {"dor_pc_pva"}
    for ext in ("selected.tsv", "selected.edgeResistance.tsv",
                "selection.log", "HallOfFame.tsv"):
        assert os.path.exists(f"{prefix}.{ext}")
