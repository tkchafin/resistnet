
import numpy as np
import pytest

from resistnet import noise_cov as nc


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
