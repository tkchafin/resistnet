import os

import pandas as pd
import pytest

from resistnet.report import RunOutputs, describe


def test_describe():
    row = pd.Series({"a": 1, "a_weight": 0.7, "a_trans": 5, "a_shape": 3.0,
                     "a_asym": 1, "b": 1, "b_weight": 0.3, "b_trans": 0,
                     "b_shape": 1.0, "b_asym": 0, "c": 0, "flow": -0.05})
    # (SAMC variables are symmetric on the lattice; a directional one, of
    # an earlier version, is labelled)
    assert describe(row, ["a", "b", "c"], samc=True) == (
        "a (monomolecular, shape 3, directional, weight 0.70) + "
        "b (linear, weight 0.30) + flow -0.050/km")
    assert describe(row, ["b"], samc=False) == "b (linear)"
    # With the maximum resistance per km, its range (both models)
    row["max_resistance"] = 20.0
    assert describe(row, ["b"], samc=True) == (
        "b (linear) + flow -0.050/km; resistance 1-20 per km")


def test_sites_with_numpy_scalars(tmp_path):
    # Site nodes can be written with numpy's scalar reprs
    prefix = str(tmp_path / "x")
    hof = pd.DataFrame({"fitness": [1.0], "a": [1], "a_weight": [1.0],
                        "a_trans": [0], "a_shape": [1.0],
                        "max_resistance": [10.0], "aic": [-1.0],
                        "r2m": [0.5], "akaike_weight": [1.0], "keep": [True]})
    hof.to_csv(f"{prefix}.HallOfFame.tsv", sep="\t", index=False)
    pd.DataFrame({
        "Label": ["s1", "s2"],
        "Node": ["(-96.5, 38.25)",
                 "(np.float64(-95.03541666666736), np.float64(36.98125))"],
        "Index": [0, 1], "Names": ["s1", "s2"]}
    ).to_csv(f"{prefix}.pointsTable.txt", sep="\t", index=False)
    sites = RunOutputs(prefix, "resistance").sites()
    assert list(sites["lon"]) == [-96.5, -95.03541666666736]
    assert list(sites["lat"]) == [38.25, 36.98125]
    assert os.path.exists(f"{prefix}.HallOfFame.tsv")
    # Standard runs of earlier versions (per reach: no max_resistance) are
    # refused
    hof.drop(columns="max_resistance").to_csv(
        f"{prefix}.HallOfFame.tsv", sep="\t", index=False)
    with pytest.raises(ValueError, match="earlier version"):
        RunOutputs(prefix, "resistance")


def test_describe_per_km():
    # Standard model per km: the range of the resistance per km
    row = pd.Series({"a": 1, "a_weight": 1.0, "a_trans": 7, "a_shape": 1.0,
                     "max_resistance": 144.6})
    assert describe(row, ["a"], samc=False) == (
        "a (inverse monomolecular, shape 1); resistance 1-145 per km")


def test_response_curves_match_fitted_model():
    # The best model's response to its variable, from modelSpec.json: on
    # the bundled example (one variable), each reach's point is its fitted
    # resistance per km (Model-Best.ResistanceEdges.tsv)
    import numpy as np
    import resistnet
    from resistnet.report import fig_response
    prefix = os.path.join(os.path.dirname(resistnet.__file__), "data",
                          "example_output", "resistance", "nmt")
    run = RunOutputs(prefix, "resistance")
    assert run.per_km
    fig = fig_response(run)
    curve, dots = fig.data
    assert curve.y.min() >= 1.0
    edges = pd.read_csv(f"{prefix}.Model-Best.ResistanceEdges.tsv",
                        sep="\t", index_col=0)["Resistance"]
    fitted = edges.loc[[int(r) for r in dots.customdata]].to_numpy()
    np.testing.assert_allclose(dots.y, fitted, rtol=1e-9)


def test_log_ticks():
    from resistnet.report import _log_ticks
    assert _log_ticks(1.0, 145.0) == [1, 2, 5, 10, 20, 50, 100]
    assert len(_log_ticks(74.0, 78.0)) >= 2


def test_contributions_figure():
    # Per km: distance's and each variable's share of the best model's
    # resistance per km (bestModel.tsv), which add up to 1
    import resistnet
    from resistnet.plotting import COLOURS
    from resistnet.report import fig_contributions
    prefix = os.path.join(os.path.dirname(resistnet.__file__), "data",
                          "example_output", "resistance", "nmt")
    fig = fig_contributions(RunOutputs(prefix, "resistance"))
    bar = fig.data[0]
    assert "distance" in bar.y
    assert abs(sum(bar.x) - 1) < 1e-9
    assert bar.marker.color[list(bar.y).index("distance")] == \
        COLOURS["reference"]


def test_duplicates_per_km_merged(tmp_path):
    # Chains converging on the same model per km find slightly different
    # maximum resistances: listed once, with the chains counted and their
    # Akaike weights summed; a different model stays separate
    prefix = str(tmp_path / "x")
    pd.DataFrame({
        "fitness": [-503.57177, -503.57172, -495.6],
        "a": [1, 1, 1], "a_weight": [1.0, 1.0, 1.0], "a_trans": [7, 7, 7],
        "a_shape": [1.0, 1.0, 2.0],
        "max_resistance": [122.4, 123.6, 35.7],
        "loglik": [258.79, 258.79, 254.8],
        "aic": [-503.57177, -503.57172, -495.6], "r2m": [0.77] * 3,
        "akaike_weight": [0.49, 0.49, 0.02], "keep": [True] * 3}
    ).to_csv(f"{prefix}.HallOfFame.tsv", sep="\t", index=False)
    models = RunOutputs(prefix, "resistance").models
    assert len(models) == 2
    assert models.iloc[0]["chains"] == 2
    assert abs(models.iloc[0]["akaike_weight"] - 0.98) < 1e-12


def test_report_selected_model(tmp_path):
    # With the stepwise selection's outputs, the report shows the selected
    # model first (cards, close alternatives, hump check, response curves,
    # a map layer), then the TPE search's; without them, as before
    import json
    import shutil
    import resistnet
    from resistnet.report import _selection_parts, build_report
    src = os.path.join(os.path.dirname(resistnet.__file__), "data",
                       "example_output", "resistance")
    out = tmp_path / "nmt"
    shutil.copytree(src, out / "resistance")
    prefix = str(out / "resistance" / "nmt")
    with open(build_report(str(out), verbose=False)) as fh:
        page = fh.read()
    assert "<h3>Selected model</h3>" not in page
    assert "<h3>TPE search (MLPE)</h3>" not in page

    # The selection's files, as stepwise.write_selection() writes them
    # (here with the Hall of Fame's best model)
    with open(f"{prefix}.modelSpec.json") as fh:
        spec = json.load(fh)
    spec["models"] = spec["models"][:1]
    m = spec["models"][0]
    with open(f"{prefix}.selected.modelSpec.json", "w") as fh:
        json.dump(spec, fh)
    v = list(m["variables"])[0]
    var = m["variables"][v]
    sel = {"likelihood": "locus", "thr": 6.0, "aic": -580.0,
           "selected": [v], "drop_costs": {v: 16.2},
           "model": {"vars": [v], "aic": -580.0, "K": m["max_resistance"],
                     "spec": {v: [1.0, var["transform"], var["shape"]]}},
           "paths": {"distance": [{"step": "start", "vars": [],
                                   "aic": -570.0}]},
           "alternatives": [{"vars": ["a", "b"], "aic": -581.0,
                             "delta": 3.5}],
           "alternatives_within": 4.0,
           "hump_check": {"a": {"gain": 7.5, "kind": "add",
                                "spec": [0.5, 2, 1.0]},
                          v: {"gain": -1.0, "kind": "swap",
                              "spec": [1.0, 3, 2.0]}}}
    with open(f"{prefix}.selection.json", "w") as fh:
        json.dump(sel, fh)
    edges = pd.read_csv(f"{prefix}.Model-Best.ResistanceEdges.tsv",
                        sep="\t")
    pd.DataFrame({"HYRIV_ID": edges["EDGE_ID"],
                  "resistance": edges["Resistance"] * 2.0,
                  "resistance_per_km": edges["Resistance"]}).to_csv(
        f"{prefix}.selected.edgeResistance.tsv", sep="\t", index=False)
    with open(build_report(str(out), verbose=False)) as fh:
        page = fh.read()
    assert page.index("<h3>Selected model</h3>") < \
        page.index("<h3>TPE search (MLPE)</h3>")
    assert "TPE search&#x27;s best model" in page
    assert "locus likelihood" in page
    assert ">10.0<" in page                         # vs distance alone
    assert f"{v} 16.2" in page                      # cost of dropping
    assert "<td class=\"\">a + b</td>" in page      # close alternatives
    assert ">1 other model<" in page
    assert "<b>Hump check:</b>" in page and "a (added: 7.5)" in page
    assert "rerun with --transforms all" in page
    assert "The selected model's response" in page
    assert "Selected model: resistance" in page     # map layer

    # With the hump rerun: its outcome, kept or not
    run = RunOutputs(prefix, "resistance")
    run.selection["hump_rerun"] = {
        "start": {"variable": "a", "kind": "add", "spec": [0.5, 2, 1.0]},
        "transforms": list(range(9)),
        "first": {"selected": [], "criterion": -570.0},
        "rerun": {"selected": ["a", v], "criterion": -578.0},
        "kept": "rerun"}
    text = "".join(_selection_parts(run))
    assert "the selection was rerun with the Ricker family" in text
    assert f"a + {v} (criterion -578.00), is the model above" in text
    assert "the first selection, distance alone (criterion -570.00)" in text
    assert "rerun with --transforms all" not in text
    run.selection["hump_rerun"]["kept"] = "first"
    text = "".join(_selection_parts(run))
    assert "was not lower than the first" in text

    # A hump check without a gain of thr; no close alternative; distance
    # alone selected
    run = RunOutputs(prefix, "resistance")
    run.selection["hump_check"]["a"]["gain"] = 2.0
    run.selection["alternatives"] = []
    text = "".join(_selection_parts(run))
    assert "no humped (Ricker-family) transformation" in text
    assert "largest gain 2.0, a" in text
    assert "<td class=\"\">a + b</td>" not in text
    assert ">none<" in text
    run.selection["model"]["spec"] = {}
    run.selection["drop_costs"] = {}
    text = "".join(_selection_parts(run))
    assert "distance alone (no variable)" in text
    assert "vs distance alone" not in text
