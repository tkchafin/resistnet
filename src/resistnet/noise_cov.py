"""
The sampling covariance of pairwise linearised FST, for the network
likelihood (network_likelihood.ScorerCov).

On a river network every pair of sites is joined by one path, so pairs whose
paths share reaches share those reaches' drift: their genetic distances are
correlated far beyond what MLPE's site effects describe, and MLPE's AIC
treats that shared noise as independent evidence (it added spurious
variables even on data simulated exactly under the model; ResistNet
simulation study, 2026-12). The likelihood therefore takes the covariance of
the distances' noise, S, as known structure (its scale is fitted).

S is measured from the data's own loci (locus_cov()): each locus's Weir &
Cockerham numerator and denominator per pair (autoStreamTree's
population_locus_components(), e.g. from the --vcf input after SNPio
filtering, or its --locus_components output), jackknifed over loci or over
blocks of linked SNPs (e.g. the SNPs of one RAD locus), with shrinkage.
"""
import numpy as np
from sklearn.covariance import LedoitWolf


def _jackknife(full, loo):
    """Ledoit-Wolf covariance of the estimate from leave-one-out values
    (L x pairs): pseudo-values L full - (L - 1) loo"""
    L = loo.shape[0]
    z = L * full[None] - (L - 1) * loo
    lw = LedoitWolf().fit(z)
    return lw.covariance_ / L, float(lw.shrinkage_)


def cov_from_components(num, den, blocks=None):
    """
    Covariance of pooled linearised FST (F = sum num / sum den over loci;
    F / (1 - F)) from per-locus Weir & Cockerham terms (loci x pops x pops,
    autoStreamTree's --locus_components), jackknifed over loci, or over
    blocks of loci (e.g. the SNPs of one RAD locus or chromosome) when
    blocks (one label per locus) is given.

    Returns:
        tuple: (S, full, shrinkage), S and full in the order of the upper
               triangle of the pops.
    """
    num = np.asarray(num, float)
    den = np.asarray(den, float)
    n = num.shape[1]
    iu = np.triu_indices(n, 1)
    a, t = num[:, iu[0], iu[1]], den[:, iu[0], iu[1]]
    if blocks is not None:
        _, inv = np.unique(np.asarray(blocks).astype(str),
                           return_inverse=True)
        k = inv.max() + 1
        ab = np.zeros((k, a.shape[1]))
        tb = np.zeros((k, a.shape[1]))
        np.add.at(ab, inv, a)
        np.add.at(tb, inv, t)
        a, t = ab, tb
    A, T = a.sum(0), t.sum(0)

    def lin(x, y):
        with np.errstate(divide="ignore", invalid="ignore"):
            F = x / y
            return F / (1.0 - F)
    full = lin(A, T)
    loo = lin(A[None] - a, T[None] - t)
    if not (np.all(np.isfinite(full)) and np.all(np.isfinite(loo))):
        raise ValueError("per-locus terms give undefined linearised FST for "
                         "some pair (no shared data?)")
    S, lam = _jackknife(full, loo)
    return S, full, lam


# --------------------------------------------------------------------------
# entry points
# --------------------------------------------------------------------------
def site_order(net):
    """Site labels in the order of the network's pairs"""
    return [net._points_labels[k] for k in net._points_snapped.keys()]


def read_components(path):
    """autoStreamTree's <out>.locusComponents.npz: pops, num, den, blocks"""
    d = np.load(path, allow_pickle=True)
    out = dict(pops=[str(x) for x in d["pops"]], num=d["num"], den=d["den"])
    out["blocks"] = d["blocks"] if "blocks" in d.files else None
    return out


def vcf_components(vcf, popmap, coords, concat="none"):
    """
    Per-locus Weir & Cockerham terms of the sites in coords from a VCF and
    a population map, with autoStreamTree (>= 1.2.0)
    population_locus_components(); concat as autoStreamTree's -C ("none":
    each SNP a locus, jackknifed in blocks of the CHROM; "loc": the SNPs
    of each CHROM one locus).
    """
    from autostreamtree.functions import (population_locus_components,
                                          read_popmap)
    from resistnet.utils import read_points_table
    sites = set(read_points_table(coords)["sample"])
    inds = {i: s for i, s in read_popmap(popmap).items() if s in sites}
    return population_locus_components(vcf, inds, concat=concat)


def locus_cov(comp, names, blocks=True):
    """
    S from per-locus terms (dict pops, num, den[, blocks], e.g.
    read_components() or autoStreamTree's population_locus_components()),
    in the order of the sites names.
    """
    pops = [str(x) for x in comp["pops"]]
    missing = [x for x in names if str(x) not in pops]
    if missing:
        raise ValueError("sites without per-locus data: "
                         + ", ".join(map(str, missing)))
    ix = [pops.index(str(x)) for x in names]
    num = np.asarray(comp["num"])[:, ix][:, :, ix]
    den = np.asarray(comp["den"])[:, ix][:, :, ix]
    bl = comp.get("blocks") if blocks else None
    if bl is not None and len(np.unique(np.asarray(bl).astype(str))) in (
            1, len(bl)):
        bl = None   # one block, or one locus per block: plain jackknife
    return cov_from_components(num, den, bl)
