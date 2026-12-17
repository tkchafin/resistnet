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


def test_select_restricted_transforms():
    # --transforms: only the codes given are screened and re-chosen. "a"
    # pays only with transform 2 (a Ricker form), so under the monotone
    # set it cannot enter; a start with transform 2 is re-chosen
    from resistnet.params import MONOTONE
    gains = {"a": 20.0, "b": 4.0, "c": 1.0, "d": 0.0}
    best = {"a": 2, "b": 5, "c": 1, "d": 0}
    sc = FakeScorer(gains, best)
    sc.transforms = MONOTONE
    tried = []
    orig = sc.aic

    def spy(spec, K, full=False):
        tried.extend(int(x[1]) for x in spec.values())
        return orig(spec, K, full)
    sc.aic = spy
    r = sw.select(sc, {"a": (1.0, 2, 3.0)}, 5.0, thr=2.0,
                  log=lambda s: None)
    assert r["model"].vars() == ("b",)
    assert r["model"].spec["b"][1] == 5
    assert tried and set(tried) <= set(MONOTONE)
    # all transformations (default): "a" enters with its Ricker form
    sc = FakeScorer(gains, best)
    r = sw.select(sc, {}, 5.0, thr=2.0, log=lambda s: None)
    assert r["model"].vars() == ("a", "b")


class SetScorer(FakeScorer):
    """AIC gain of each set of variables given directly (any transform;
    sets not listed: the sum of their variables' own gains)"""

    def __init__(self, sets):
        self.sets = {frozenset(k): g for k, g in sets.items()}
        cols = sorted({v for k in sets for v in k})
        super().__init__({v: self.sets.get(frozenset(v), 0.0)
                          for v in cols}, {v: 0 for v in cols})

    def aic(self, spec, K, full=False):
        self.nev += 1
        if not spec:
            return 100.0
        g = self.sets.get(frozenset(spec),
                          sum(self.gains[v] for v in spec))
        return 100.0 - g + (np.log(K) - np.log(20.0)) ** 2 + sum(
            (np.log(s) - np.log(3.0)) ** 2 for (w, t, s) in spec.values())


def test_select_pair_drop():
    # a and b each cost 7 to drop but 9.2 together (each gains 2.2 alone):
    # at threshold 6 the pair is worse than distance alone (criterion
    # 100 - 9.2 + 12 = 102.8 against 100), which only dropping both finds
    sc = SetScorer({"a": 2.2, "b": 2.2, "ab": 9.2, "c": 0.0, "d": 0.0})
    msgs = []
    r = sw.select(sc, {"a": (1.0, 0, 3.0), "b": (1.0, 0, 3.0)}, 20.0,
                  thr=6.0, log=msgs.append)
    assert r["model"].vars() == ()
    assert r["stages"]["2"]["vars"] == ["a", "b"]
    assert any("two-move check: -a -b" in s for s in msgs)


def test_no_pair_drop_under_monotone():
    # the same pair under the monotone set (no Ricker family): the pair is
    # not dropped together (in the simulations it only ever removed true
    # pairs there), so both starts' end, a + b, is kept
    from resistnet.params import MONOTONE
    sc = SetScorer({"a": 2.2, "b": 2.2, "ab": 9.2, "c": 0.0, "d": 0.0})
    sc.transforms = MONOTONE
    assert not sw.pair_drop(sc)
    msgs = []
    r = sw.select(sc, {"a": (1.0, 0, 3.0), "b": (1.0, 0, 3.0)}, 20.0,
                  thr=6.0, log=msgs.append)
    assert r["model"].vars() == ("a", "b")
    assert not any("two-move check: -a -b" in s for s in msgs)
    # the Ricker family searched (all, or the hump rerun's set): dropped
    sc.transforms = tuple(sorted(set(MONOTONE) | set(sw.RICKER)))
    assert sw.pair_drop(sc)


def test_select_alternatives():
    # the pair drop's case: distance alone is selected (criterion 100); the
    # pair {a, b} (102.8) and each alone (103.8) are close alternatives;
    # c and d (106) are not
    sc = SetScorer({"a": 2.2, "b": 2.2, "ab": 9.2, "c": 0.0, "d": 0.0})
    msgs = []
    r = sw.select(sc, {"a": (1.0, 0, 3.0), "b": (1.0, 0, 3.0)}, 20.0,
                  thr=6.0, log=msgs.append)
    assert r["model"].vars() == ()
    alt = r["alternatives"]
    assert [a["vars"] for a in alt] == [["a", "b"], ["a"], ["b"]] or \
        [a["vars"] for a in alt] == [["a", "b"], ["b"], ["a"]]
    assert alt[0]["delta"] == pytest.approx(2.8, abs=0.05)
    assert alt[1]["delta"] == pytest.approx(3.8, abs=0.05)
    assert all(a["delta"] >= 0 for a in alt)
    assert any("close alternatives" in s and "a + b (+2.80)" in s
               for s in msgs)
    assert sc.seen is None                  # recording stops with select()
    m = sw.Model({}, 1.0, 100.0)
    seen = {("a",): sw.Model({"a": (1.0, 0, 3.0)}, 20.0, 96.0),
            ("b",): sw.Model({"b": (1.0, 0, 3.0)}, 20.0, 99.0),
            (): sw.Model({}, 1.0, 100.0)}
    assert sw.alternatives(m, seen, 6.0) == [
        dict(vars=["a"], aic=96.0, delta=2.0)]
    assert sw.alternatives(m, seen, 6.0, within=6.0)[1]["vars"] == ["b"]
    # a clear selection: nothing close
    sc = FakeScorer({"a": 20.0, "b": 0.0}, {"a": 2, "b": 0})
    msgs = []
    r = sw.select(sc, {}, 5.0, thr=6.0, log=msgs.append)
    assert r["model"].vars() == ("a",) and r["alternatives"] == []
    assert not any("close alternatives" in s for s in msgs)


def test_select_pair_add():
    # a and b gain nothing alone and 20 together: one-at-a-time steps from
    # distance alone never reach them; the pair add does (criterion at 6:
    # 100 - 20 + 12 = 92 against 100)
    sc = SetScorer({"a": 0.0, "b": 0.0, "ab": 20.0, "c": 0.0, "d": 0.0})
    msgs = []
    r = sw.select(sc, {}, 20.0, thr=6.0, log=msgs.append)
    assert r["model"].vars() == ("a", "b")
    assert any("pair add: +a +b" in s and "taken" in s for s in msgs)
    # A stand-in s (gains 10 alone; a or b beside it gains nothing): from
    # distance the search takes s; the pair add with s dropped reaches the
    # pair (92 against 96 for s)
    sc = SetScorer({"a": 0.0, "b": 0.0, "s": 10.0, "ab": 20.0,
                    "abs": 21.0, "c": 0.0})
    msgs = []
    r = sw.select(sc, {}, 20.0, thr=6.0, log=msgs.append)
    assert r["model"].vars() == ("a", "b")
    assert r["stages"]["2"]["vars"] == ["a", "b"]
    assert any("pair add: +a +b -s" in s for s in msgs)
    # A pair gaining less than 2 thr together is not added (100 - 11 + 12)
    sc = SetScorer({"a": 0.0, "b": 0.0, "ab": 11.0, "c": 0.0})
    r = sw.select(sc, {}, 20.0, thr=6.0, log=lambda s: None)
    assert r["model"].vars() == ()


def test_select_both_ends_rethresholded():
    # threshold 2: the TPE start ends at the truth {a, b} (criterion 86),
    # distance alone at {a, c, d} (83, lower; each of its variables costs
    # 8.5-9 to drop, so it stays at 6: 95); at 6 the truth is better (94)
    sc = SetScorer({"a": 10, "b": 8, "c": 11, "d": 3, "ab": 18, "ac": 14,
                    "ad": 14, "bc": 13, "bd": 11, "cd": 14.5, "abc": 19,
                    "abd": 19, "acd": 23, "bcd": 15.5, "abcd": 24})
    r = sw.select(sc, {"a": (1.0, 0, 3.0), "b": (1.0, 0, 3.0)}, 20.0,
                  thr=6.0, log=lambda s: None)
    assert r["ends"]["tpe_best"]["vars"] == ["a", "b"]
    assert r["ends"]["distance"]["vars"] == ["a", "c", "d"]
    assert r["finals"]["distance"]["vars"] == ["a", "c", "d"]
    assert r["model"].vars() == ("a", "b")
    assert r["from_start"] == "tpe_best"
    assert r["stages"]["2"]["vars"] == ["a", "b"]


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
    assert out["alternatives"] == res["alternatives"]
    assert all(a["vars"] != ["dor_pc_pva"] for a in out["alternatives"])
    tab = pd.read_csv(f"{prefix}.selected.tsv", sep="\t")
    assert list(tab["variable"]) == ["dor_pc_pva"]
    er = pd.read_csv(f"{prefix}.selected.edgeResistance.tsv", sep="\t")
    assert len(er) == len(net._predictors)
    assert er["resistance"].min() > 0
    np.testing.assert_allclose(er["resistance_per_km"],
                               er["resistance"] / net._lengths)
    assert er["resistance_per_km"].min() >= 1.0 - 1e-9
    assert os.path.getsize(f"{prefix}.selection.log") > 0
    # The selected model in modelSpec.json's format: applied to this
    # network's reaches (raw values), it gives the selected resistances
    from resistnet.predict import load_spec, standard_resistance
    spec = load_spec(f"{prefix}.selected.modelSpec.json")
    m = spec["models"][0]
    assert list(m["variables"]) == ["dor_pc_pva"]
    assert m["max_resistance"] == pytest.approx(res["model"].K)
    assert m["likelihood"] == "reach"
    lo, hi = net._predictor_range["dor_pc_pva"]
    raw = pd.DataFrame({"dor_pc_pva": lo + (hi - lo) / 10.0
                        * net._predictors["dor_pc_pva"].to_numpy()})
    np.testing.assert_allclose(standard_resistance(raw, m),
                               er["resistance_per_km"], rtol=1e-9)


def test_run_selection_skips_fixed_shapes(net, tmp_path):
    net.fixShape = True
    try:
        assert sw.run_selection(net, str(tmp_path / "x")) is None
    finally:
        net.fixShape = False


def test_hump_check():
    # "a" pays only with transform 2 (a Ricker form), so a monotone
    # selection cannot take it and the hump check finds it; "b" pays only
    # with its monotone form, so a Ricker form in its place loses its gain
    from resistnet.params import MONOTONE
    sc = FakeScorer({"a": 20.0, "b": 8.0, "c": 0.0},
                    {"a": 2, "b": 5, "c": 0})
    sc.transforms = MONOTONE
    r = sw.select(sc, {}, 5.0, thr=6.0, log=lambda s: None)
    assert r["model"].vars() == ("b",)
    hc = sw.hump_check(sc, r["model"])
    assert list(hc)[0] == "a"
    assert hc["a"]["kind"] == "add" and hc["a"]["spec"][1] == 2
    assert hc["a"]["gain"] == pytest.approx(20.0, abs=0.2)
    assert hc["b"]["kind"] == "swap" and hc["b"]["spec"][1] in sw.RICKER
    assert hc["b"]["gain"] == pytest.approx(-8.0, abs=0.2)
    assert hc["c"]["gain"] < 0.2
    assert sc.transforms == MONOTONE        # restored


def test_rerun_with_humps():
    # the hump check finds "a" (Ricker form 2) beside the monotone
    # selection "b": the rerun with the Ricker family selects both
    from resistnet.params import MONOTONE
    sc = FakeScorer({"a": 20.0, "b": 8.0, "c": 0.0},
                    {"a": 2, "b": 5, "c": 0})
    sc.transforms = MONOTONE
    r = sw.select(sc, {}, 5.0, thr=6.0, log=lambda s: None)
    hc = sw.hump_check(sc, r["model"])
    res, hr = sw.rerun_with_humps(sc, r, hc, thr=6.0, log=lambda s: None)
    assert res["model"].vars() == ("a", "b")
    assert res["model"].spec["a"][1] == 2 and res["model"].spec["b"][1] == 5
    assert hr["kept"] == "rerun"
    assert hr["start"] == dict(variable="a", kind="add",
                               spec=hc["a"]["spec"])
    assert hr["first"]["selected"] == ["b"]
    assert hr["rerun"]["selected"] == ["a", "b"]
    assert hr["rerun"]["criterion"] == pytest.approx(
        hr["first"]["criterion"] - 14.0, abs=0.3)
    assert set(sc.transforms) == set(range(9))
    assert hr["transforms"] == list(range(9))
    # no humped effect (a start that gains nothing): the rerun ends at the
    # first selection again, which is kept, with its transformations
    sc = FakeScorer({"b": 8.0, "c": 0.0}, {"b": 5, "c": 0})
    sc.transforms = MONOTONE
    r = sw.select(sc, {}, 5.0, thr=6.0, log=lambda s: None)
    fake = {"c": dict(gain=6.0, kind="add", spec=[1.0, 2, 1.0])}
    res, hr = sw.rerun_with_humps(sc, r, fake, thr=6.0, log=lambda s: None)
    assert hr["rerun"]["selected"] == ["b"]
    assert hr["kept"] == "first" and res is r
    assert sc.transforms == MONOTONE


def test_run_selection_hump_check(net, tmp_path):
    # only without the Ricker family; the bundled network's distances were
    # simulated under a Ricker form (transform 3)
    from resistnet.params import MONOTONE
    prefix = str(tmp_path / "x")
    pd.DataFrame([{"fitness": 1.0, "max_resistance": 10.0, "dor_pc_pva": 1,
                   "dor_pc_pva_weight": 1.0, "dor_pc_pva_trans": 5,
                   "dor_pc_pva_shape": 2.0}]).to_csv(
        f"{prefix}.HallOfFame.tsv", sep="\t", index=False)
    res = sw.run_selection(net, prefix, likelihood="reach", thr=6.0,
                           verbose=False, transforms=MONOTONE)
    out = json.load(open(f"{prefix}.selection.json"))
    assert list(out["hump_check"]) == ["dor_pc_pva"]
    hc = out["hump_check"]["dor_pc_pva"]
    first = out["hump_rerun"]["first"]["selected"]   # before the rerun
    assert hc["kind"] == ("swap" if "dor_pc_pva" in first else "add")
    assert res["model"].vars() == tuple(out["selected"])
    assert hc["spec"][1] in sw.RICKER and hc["gain"] > 0
    log = open(f"{prefix}.selection.log").read()
    assert "hump check" in log
    assert ("Note: with a humped" in log) == (hc["gain"] >= 6.0)
    # the gain is at least the threshold here: the selection is rerun with
    # the Ricker family, and the selection kept is written
    assert hc["gain"] >= 6.0
    hr = out["hump_rerun"]
    assert "== hump rerun" in log and "Hump rerun " in log
    assert hr["start"]["variable"] == "dor_pc_pva"
    assert out["selected"] == hr[hr["kept"]]["selected"]
    assert out["aic"] == pytest.approx(hr[hr["kept"]]["aic"], abs=1e-3)
    assert (out["transforms"] == list(range(9))) == (hr["kept"] == "rerun")
    # the rerun off: the first selection and the note only
    sw.run_selection(net, prefix, likelihood="reach", thr=6.0,
                     verbose=False, transforms=MONOTONE, hump_rerun=False)
    out = json.load(open(f"{prefix}.selection.json"))
    assert "hump_rerun" not in out
    assert out["selected"] == hr["first"]["selected"]
    log = open(f"{prefix}.selection.log").read()
    assert "rerun with --transforms all" in log
    assert "== hump rerun" not in log
    # all transformations: no check
    sw.run_selection(net, prefix, likelihood="reach", thr=6.0,
                     verbose=False)
    assert "hump_check" not in json.load(open(f"{prefix}.selection.json"))
