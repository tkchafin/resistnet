import os
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest

import resistnet
import resistnet.MLPE as mlpe
from resistnet.compare import (comparison_tables, read_null_table,
                               write_comparison)
from resistnet.model_optimisation import ModelRunnerTPE
from resistnet.resistance_network import ResistanceNetwork
from resistnet.samc_network import ResistanceNetworkSAMC

DATA = os.path.join(os.path.dirname(resistnet.__file__), "data")
VARIABLES = ["sgr_dk_rav", "ele_mt_cav", "dor_pc_pva"]


@pytest.fixture(scope="module")
def runs(tmp_path_factory):
    # Both model families fitted (briefly) to the NMT genetic distances
    tmp = tmp_path_factory.mktemp("compare")
    kw = dict(network=None, shapefile=os.path.join(DATA, "nmt.gpkg"),
              coords=os.path.join(DATA, "nmt.pointCoords.txt"),
              variables=VARIABLES,
              inmat=os.path.join(DATA, "nmt.popGenDistMat.txt"),
              agg_opts={v: "ARITH" for v in VARIABLES}, verbose=False)
    out = {}
    for family in ("resistance", "samc"):
        prefix = str(tmp / family / "nmt")
        os.makedirs(os.path.dirname(prefix))
        net = (ResistanceNetworkSAMC(sizes=None, out=prefix, **kw)
               if family == "samc" else ResistanceNetwork(out=prefix, **kw))
        runner = ModelRunnerTPE(net, seed=3, verbose=False)
        runner.run_tpe(max_evals=6, threads=1, reps=3, max_shape=10,
                       n_startup=3, out=prefix, verbose=False, plot=False)
        out[family] = (net, runner, prefix)
    return out


def test_comparison_tables(runs):
    table, summary, importance = comparison_tables(runs)
    # One ranking by AIC, with joint Akaike weights
    assert np.all(np.diff(table["aic"]) >= 0)
    assert list(table["rank"]) == list(range(1, len(table) + 1))
    assert table["akaike_weight"].sum() == pytest.approx(1.0)
    np.testing.assert_allclose(table["delta_aic"],
                               table["aic"] - table["aic"].min())
    # Each reference model once, with its number of parameters
    refs = table[table["family"] == "reference"].set_index("model")["k"]
    assert len(refs) == 4
    assert refs["population effects only (null)"] == 3
    assert refs["distance only (km; standard model)"] == 4
    assert refs["SAMC distance alone"] == 4
    # Each model once per family
    assert not table.duplicated(["family", "model", "aic"]).any()
    # k is the MLPE parameters plus the model's surface parameters
    for family, (net, runner, prefix) in runs.items():
        hof = pd.read_csv(f"{prefix}.HallOfFame.tsv", sep="\t",
                          na_values="-")
        ks = set(table.loc[table["family"] == family, "k"])
        expected = {4 + net.surface_parameters(runner._row_individual(r))
                    for _, r in hof.iterrows()}
        assert ks == expected
    # The summary sums each family's weights
    np.testing.assert_allclose(summary["akaike_weight"].sum(), 1.0)
    for _, row in summary.iterrows():
        part = table[table["family"] == row["family"]]
        assert row["best_aic"] == part["aic"].min()
        assert row["akaike_weight"] == pytest.approx(
            part["akaike_weight"].sum())
    assert set(importance["variable"]) <= set(VARIABLES)
    assert (importance["RVI"] <= 1 + 1e-12).all()


def test_comparison_requires_same_data(runs, tmp_path):
    # Families fitted to different genetic distances can't be compared
    net, runner, prefix = runs["samc"]
    moved = str(tmp_path / "nmt")
    with open(f"{prefix}.HallOfFame.tsv") as src, \
            open(f"{moved}.HallOfFame.tsv", "w") as dst:
        dst.write(src.read())
    null = read_null_table(prefix)
    null.loc["null", "aic"] += 6.0
    null.to_csv(f"{moved}.Null-Model.tsv", sep="\t")
    with pytest.raises(ValueError, match="same genetic distances"):
        comparison_tables({"resistance": runs["resistance"],
                           "samc": (net, runner, moved)})


def test_write_comparison(runs, tmp_path):
    prefix = str(tmp_path / "nmt")
    write_comparison(runs, prefix, verbose=False)
    for ext in ("modelComparison", "familySummary", "jointImportance"):
        assert os.path.exists(f"{prefix}.{ext}.tsv")
    for ext in ("modelComparison", "jointImportance", "bestFits"):
        assert os.path.getsize(f"{prefix}.{ext}.pdf") > 0
    # Each variable's importance is the sum of its parts from each family
    imp = pd.read_csv(f"{prefix}.jointImportance.tsv", sep="\t")
    np.testing.assert_allclose(imp["RVI"], imp["RVI_resistance"]
                               + imp["RVI_samc"])


def test_run_all_models(tmp_path):
    # runResistnet.py --model all: the three models, each in its own
    # subdirectory, ranked together; the coalescent's references keep the
    # parameter count they were written with (here with --coal_prefit: one
    # more, the density)
    script = os.path.join(os.path.dirname(__file__), "..", "..", "scripts",
                          "runResistnet.py")
    out = str(tmp_path / "all" / "nmt")
    p = subprocess.run(
        [sys.executable, script, "-n", os.path.join(DATA, "nmt.network"),
         "-c", os.path.join(DATA, "nmt.pointCoords.txt"),
         "-g", os.path.join(DATA, "nmt.popGenDistMat.txt"),
         "--vars", "dor_pc_pva", "--model", "all", "-i", "3", "-r", "1",
         "-S", "2", "-t", "1", "--seed", "1", "--coal_prefit",
         "--coal_density_range", "100", "1000",
         "--likelihood", "mlpe", "-o", out],
        capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-2000:]
    for model in ("resistance", "samc", "coalescent"):
        assert os.path.exists(
            os.path.join(out, model, "nmt.HallOfFame.tsv"))
    ranking = pd.read_csv(os.path.join(out, "nmt.modelComparison.tsv"),
                          sep="\t")
    assert {"resistance", "samc", "coalescent"} <= set(ranking["family"])
    summary = pd.read_csv(os.path.join(out, "nmt.familySummary.tsv"),
                          sep="\t")
    assert "coalescent" in set(summary["family"])
    null = pd.read_csv(os.path.join(out, "coalescent", "nmt.Null-Model.tsv"),
                       sep="\t", index_col=0, keep_default_na=False,
                       na_values=[""])
    flow = ranking[ranking["model"].str.startswith("coalescent flow alone")]
    assert len(flow) == 1
    assert int(flow["k"].iloc[0]) == round(
        (null.loc["coal_flow", "aic"] + 2 * null.loc["coal_flow", "loglik"])
        / 2)
    assert int(flow["k"].iloc[0]) == 6   # MLPE's 4, the rate, the density
    assert os.path.exists(os.path.join(out, "nmt.report.html"))


def test_run_both_models_layout(tmp_path):
    # runResistnet.py --model both writes each model's outputs to its own
    # subdirectory, and the comparison above them
    script = os.path.join(os.path.dirname(__file__), "..", "..", "scripts",
                          "runResistnet.py")
    out = str(tmp_path / "res" / "nmt")
    p = subprocess.run(
        [sys.executable, script, "-n", os.path.join(DATA, "nmt.network"),
         "-c", os.path.join(DATA, "nmt.pointCoords.txt"),
         "-g", os.path.join(DATA, "nmt.popGenDistMat.txt"),
         "--vars", "dor_pc_pva", "--model", "both", "-i", "4", "-r", "2",
         "-S", "2", "-t", "1", "--seed", "1",
         "--likelihood", "mlpe", "-o", out],
        capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-2000:]
    for model in ("resistance", "samc"):
        assert os.path.exists(
            os.path.join(out, model, "nmt.HallOfFame.tsv"))
    assert os.path.exists(
        os.path.join(out, "samc", "nmt.Model-Best.CFPTMatrix.tsv"))
    for ext in ("modelComparison", "familySummary", "jointImportance"):
        assert os.path.exists(os.path.join(out, f"nmt.{ext}.tsv"))

    # The pairwise tables: genetic distances as in the input, and model
    # distances as in the written matrices (SAMC: the mean of the two
    # directions, by default)
    gen = pd.read_csv(os.path.join(DATA, "nmt.popGenDistMat.txt"),
                      sep="\t", index_col=0)
    for model, kind in (("resistance", "ResistanceMatrix"),
                        ("samc", "CFPTMatrix")):
        prefix = os.path.join(out, model, "nmt")
        pw = pd.read_csv(f"{prefix}.pairwise.tsv", sep="\t")
        assert len(pw) == 14 * 13 // 2
        np.testing.assert_allclose(
            pw["genetic_distance"],
            [gen.loc[a, b] for a, b in zip(pw["site1"], pw["site2"])],
            rtol=1e-12)
        M = pd.read_csv(f"{prefix}.Model-Best.{kind}.tsv", sep="\t",
                        index_col=0)
        M.columns = M.columns.astype(str)
        combine = (lambda x, y: (x + y) / 2)  # SAMC: the mean, its default
        np.testing.assert_allclose(
            pw["best_model_distance"],
            [combine(M.loc[a, b], M.loc[b, a])
             for a, b in zip(pw["site1"], pw["site2"])], rtol=1e-12)
        # River distance is the distance-only reference model's distance:
        # MLPE on it gives that model's log-likelihood
        n = 14
        iu = np.triu_indices(n, 1)
        sites = list(dict.fromkeys(list(pw["site1"]) + list(pw["site2"])))
        pos = {s: i for i, s in enumerate(sites)}
        X, Y = np.zeros((n, n)), np.zeros((n, n))
        for a, b, km, g in zip(pw["site1"], pw["site2"], pw["river_km"],
                               pw["genetic_distance"]):
            i, j = pos[a], pos[b]
            X[i, j] = X[j, i] = km
            Y[i, j] = Y[j, i] = g
        assert np.all(X[iu] > 0)
        null = pd.read_csv(f"{prefix}.Null-Model.tsv", sep="\t",
                           index_col=0, keep_default_na=False,
                           na_values=[""])
        assert mlpe.MLPE(Y, X, scale=True)["loglik"].iloc[0] == \
            pytest.approx(float(null.loc["distance_only", "loglik"]),
                          abs=1e-6)

    # The interactive report, with both models and their comparison
    with open(os.path.join(out, "nmt.report.html")) as fh:
        page = fh.read()
    for section in ('id="comparison"', 'id="resistance"', 'id="samc"'):
        assert section in page
    assert page.count('class="plotly-graph-div"') >= 10

    # ensembleResistnet.py finds runs in the model subdirectories; with
    # both models there, --model picks one
    ens = os.path.join(os.path.dirname(script), "ensembleResistnet.py")
    args = [sys.executable, ens, "-n", os.path.join(DATA, "nmt.network"),
            "-i", str(tmp_path / "res"), "-c", "HYRIV_ID",
            "-C", os.path.join(DATA, "nmt.pointCoords.txt"), "-t", "1", "-X"]
    p = subprocess.run(args + ["-o", str(tmp_path / "mix")],
                       capture_output=True, text=True)
    assert p.returncode != 0
    assert "--model" in p.stderr + p.stdout
    p = subprocess.run(args + ["-o", str(tmp_path / "ens"), "--model",
                               "samc"], capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-2000:]
    assert os.path.exists(str(tmp_path / "ens.Model-Best.CFPTMatrix.tsv"))

    # Standard runs per km (with max_resistance) are averaged per km: the
    # ensemble's best model is the run's
    p = subprocess.run(args + ["-o", str(tmp_path / "ens_km"), "--model",
                               "resistance"], capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-2000:]
    run_best = pd.read_csv(
        os.path.join(out, "resistance", "nmt.Model-Best.ResistanceMatrix.tsv"),
        sep="\t", index_col=0)
    ens_best = pd.read_csv(str(tmp_path / "ens_km.Model-Best."
                               "ResistanceMatrix.tsv"), sep="\t", index_col=0)
    np.testing.assert_allclose(ens_best.loc[run_best.index, run_best.columns],
                               run_best, rtol=1e-12)
    # Runs of earlier versions, per reach (no max_resistance column), are
    # refused
    hof = pd.read_csv(os.path.join(out, "resistance", "nmt.HallOfFame.tsv"),
                      sep="\t")
    reach = tmp_path / "reach"
    reach.mkdir()
    hof.drop(columns="max_resistance").to_csv(
        reach / "nmt.HallOfFame.tsv", sep="\t", index=False)
    p = subprocess.run(args[:5] + [str(reach)] + args[6:]
                       + ["-o", str(tmp_path / "ens_reach")],
                       capture_output=True, text=True)
    assert p.returncode != 0
    assert "earlier versions" in p.stderr + p.stdout
