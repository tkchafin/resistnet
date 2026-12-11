import os
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest

import autostreamtree
from autostreamtree.functions import population_distances, read_popmap

import resistnet.utils as utils
from resistnet.params import parseArgs

# autoStreamTree's test data: a VCF, a population map, the individuals'
# coordinates and a HydroRIVERS network with HydroATLAS covariates
AST = os.path.join(os.path.dirname(autostreamtree.__file__), "data")
VCF = os.path.join(AST, "test_sub100.vcf.gz")
POPMAP = os.path.join(AST, "test.popmap")
SITES = ["sing", "pipp", "dort", "kame", "pach", "thew"]


@pytest.fixture
def site_coords(tmp_path):
    # Sites at their individuals' mean coordinates, in a non-sorted order
    inds = pd.read_csv(os.path.join(AST, "test.coords"), sep="\t")
    pops = read_popmap(POPMAP)
    inds["site"] = inds["sample"].map(pops)
    xy = inds[inds["site"].isin(SITES)].groupby("site")[["lat", "long"]]
    xy = xy.mean().loc[SITES].reset_index().rename(columns={"site": "sample"})
    path = tmp_path / "sites.tsv"
    xy.to_csv(path, sep="\t", index=False)
    return str(path)


def test_vcf_distances_matches_autostreamtree(site_coords, tmp_path):
    # The matrix is autoStreamTree's for the sites' individuals, in the
    # order of the coordinates table
    out = str(tmp_path / "run")
    fname = utils.vcf_distances(VCF, POPMAP, site_coords, out,
                                dist="LINFST", concat="none")
    assert fname == f"{out}.popGenDistMat.txt"
    mat = pd.read_csv(fname, sep="\t", index_col=0)
    assert list(mat.index) == SITES and list(mat.columns) == SITES
    pops = {i: s for i, s in read_popmap(POPMAP).items() if s in SITES}
    ref = population_distances(VCF, pops, dist="LINFST", concat="none")
    np.testing.assert_allclose(mat.to_numpy(),
                               ref.loc[SITES, SITES].to_numpy(),
                               rtol=0, atol=1e-12)
    # Only the sites' individuals count: the same with all populations
    full = population_distances(VCF, POPMAP, dist="LINFST", concat="none")
    np.testing.assert_allclose(mat.to_numpy(),
                               full.loc[SITES, SITES].to_numpy(),
                               rtol=0, atol=1e-12)


def test_vcf_distances_site_without_individuals(site_coords, tmp_path):
    xy = pd.read_csv(site_coords, sep="\t")
    xy.loc[len(xy)] = ["nowhere", xy["lat"].iloc[0], xy["long"].iloc[0]]
    path = tmp_path / "more_sites.tsv"
    xy.to_csv(path, sep="\t", index=False)
    with pytest.raises(ValueError, match="nowhere"):
        utils.vcf_distances(VCF, POPMAP, str(path), str(tmp_path / "x"))


@pytest.mark.parametrize("args, message", [
    (["--vcf", VCF, "--popmap", POPMAP, "-g", "gen.tsv"], "can't both"),
    (["--vcf", VCF], "needs --popmap"),
])
def test_vcf_options_checked(args, message, monkeypatch, capsys):
    monkeypatch.setattr(sys, "argv", ["runResistnet.py", "-c", "c.tsv",
                                      "-s", "net.shp", "-v", "x"] + args)
    with pytest.raises(SystemExit):
        parseArgs()
    assert message in capsys.readouterr().err


def test_run_with_vcf(site_coords, tmp_path):
    # runResistnet.py --vcf: the matrix is written to the output directory
    # and fitted, as if given with -g
    script = os.path.join(os.path.dirname(__file__), "..", "..", "scripts",
                          "runResistnet.py")
    out = str(tmp_path / "res" / "test")
    p = subprocess.run(
        [sys.executable, script, "-s", os.path.join(AST, "test.shp"),
         "-c", site_coords, "--vcf", VCF, "--popmap", POPMAP,
         "--gendist", "FST", "--vars", "dor_pc_pva", "-i", "3", "-r", "1",
         "-S", "2", "-t", "1", "--seed", "1", "--no_filter",
         "--likelihood", "mlpe", "-o", out],
        capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-2000:]
    fname = os.path.join(out, "test.popGenDistMat.txt")
    mat = pd.read_csv(fname, sep="\t", index_col=0)
    ref = population_distances(VCF, POPMAP, dist="FST")
    np.testing.assert_allclose(mat.to_numpy(),
                               ref.loc[SITES, SITES].to_numpy(),
                               rtol=0, atol=1e-12)
    pw = pd.read_csv(os.path.join(out, "resistance", "test.pairwise.tsv"),
                     sep="\t")
    assert len(pw) == len(SITES) * (len(SITES) - 1) // 2
    np.testing.assert_allclose(
        pw["genetic_distance"],
        [mat.loc[a, b] for a, b in zip(pw["site1"], pw["site2"])],
        rtol=1e-12)


@pytest.mark.parametrize("concat", ["none", "loc"])
def test_vcf_components_match_distances(site_coords, tmp_path, concat):
    # --likelihood locus with --vcf: the per-locus terms of the sites'
    # individuals pool to the LINFST matrix of --vcf (before autoStreamTree
    # sets negative values to 0), and give a valid noise covariance
    from resistnet import noise_cov as nc
    comp = nc.vcf_components(VCF, POPMAP, site_coords, concat=concat)
    assert sorted(comp["pops"]) == sorted(SITES)
    out = str(tmp_path / "run")
    mat = pd.read_csv(utils.vcf_distances(VCF, POPMAP, site_coords, out,
                                          dist="LINFST", concat=concat),
                      sep="\t", index_col=0)
    S, full, lam = nc.locus_cov(comp, SITES)
    y = mat.loc[SITES, SITES].to_numpy()[np.triu_indices(len(SITES), 1)]
    pos = y > 0
    np.testing.assert_allclose(full[pos], y[pos], rtol=0, atol=1e-10)
    assert np.all(full[~pos] <= 1e-10)
    assert S.shape == (len(y), len(y))
    assert np.all(np.linalg.eigvalsh(S) > 0)


def test_filter_vcf(site_coords, tmp_path):
    # SNPio filtering: the sites' individuals only, fewer SNPs with a
    # stricter minor allele frequency, distances computed from the result
    import pysam
    out = str(tmp_path / "x")
    gz, n = utils.filter_vcf(VCF, POPMAP, site_coords, out)
    assert os.path.exists(gz) and os.path.exists(gz + ".tbi")
    # no stray copy from SNPio, in the output folder or the working one
    assert not os.path.exists(f"{out}.filtered.nremover.vcf.gz")
    assert not os.path.exists("x.filtered.nremover.vcf.gz")
    with pysam.VariantFile(gz) as fh:
        samples = set(fh.header.samples)
        nrec = sum(1 for _ in fh.fetch())
    pops = read_popmap(POPMAP)
    assert {pops[i] for i in samples} == set(SITES)
    assert nrec == n["snps"] <= n["snps_in"]
    _, n2 = utils.filter_vcf(VCF, POPMAP, site_coords, str(tmp_path / "y"),
                             min_maf=0.2)
    assert n2["snps"] < n["snps"]
    # every filter off but the biallelic / monomorphic checks: no fewer
    _, n3 = utils.filter_vcf(VCF, POPMAP, site_coords, str(tmp_path / "z"),
                             max_missing_ind=1, max_missing_locus=1,
                             min_mac=0)
    assert n3["snps"] >= n["snps"]
    mat = pd.read_csv(utils.vcf_distances(gz, POPMAP, site_coords, out),
                      sep="\t", index_col=0)
    assert list(mat.index) == SITES


def test_filter_vcf_relative_out(site_coords, tmp_path, monkeypatch):
    # a relative output prefix in a subfolder, as runResistnet.py passes
    # with the default -o output (output/output): SNPio's files are found
    # after the change to the output folder
    monkeypatch.chdir(tmp_path)
    os.makedirs("sub")
    gz, n = utils.filter_vcf(VCF, POPMAP, site_coords, "sub/x")
    assert os.path.exists(gz) and os.path.exists(gz + ".tbi")
    assert os.path.samefile(os.path.dirname(os.path.abspath(gz)), "sub")
    assert n["snps"] <= n["snps_in"]
    assert not os.path.exists("sub/x.filtered.nremover.vcf.gz")
    assert not os.path.exists("x.filtered.nremover.vcf.gz")


def test_cli_selection_from_vcf(site_coords, tmp_path):
    # runResistnet.py with the defaults and a VCF: SNPio filtering, the TPE
    # search, then the selection under the measured noise covariance
    import json
    script = os.path.join(os.path.dirname(__file__), "..", "..", "scripts",
                          "runResistnet.py")
    # -o relative to the working directory, as usually given
    script = os.path.abspath(script)
    out = str(tmp_path / "run" / "test")
    p = subprocess.run(
        [sys.executable, script, "-s", os.path.join(AST, "test.shp"),
         "-c", site_coords, "--vcf", VCF, "--popmap", POPMAP,
         "--vars", "dor_pc_pva", "-i", "3", "-r", "1", "-S", "2", "-t", "1",
         "--seed", "1", "-o", os.path.join("run", "test")],
        capture_output=True, text=True, cwd=tmp_path)
    assert p.returncode == 0, p.stderr[-2000:]
    assert os.path.exists(os.path.join(out, "test.filtered.vcf.gz"))
    prefix = os.path.join(out, "resistance", "test")
    sel = json.load(open(f"{prefix}.selection.json"))
    assert sel["likelihood"] == "locus"
    assert set(sel["selected"]) <= {"dor_pc_pva"}
    for ext in ("selected.tsv", "selected.edgeResistance.tsv",
                "selection.log", "HallOfFame.tsv"):
        assert os.path.exists(f"{prefix}.{ext}")
