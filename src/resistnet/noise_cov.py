"""
The sampling covariance of pairwise linearised FST, for the network
likelihood (network_likelihood.ScorerCov).

On a river network every pair of sites is joined by one path, so pairs whose
paths share reaches share those reaches' drift: their genetic distances are
correlated far beyond what MLPE's site effects describe, and MLPE's AIC
treats that shared noise as independent evidence (it added spurious
variables even on data simulated exactly under the model; ResistNet
simulation study, 2026-12). The likelihood therefore takes the covariance of
the distances' noise, S, as known structure (its scale is fitted). Two
sources:

* locus_cov(): from per-locus terms of the data (autoStreamTree's
  --locus_components output, or population_locus_components()): each
  locus's Weir & Cockerham numerator and denominator per pair, jackknifed
  over loci (or over blocks of linked SNPs), with Ledoit-Wolf shrinkage.
* simulated_cov(): from loci simulated on the network itself, with the
  structured coalescent on a chain of demes along every reach (distance
  alone by default), the coalescent density set so that the median expected
  linearised FST equals the data's. The structure of S comes mostly from
  the network and the sampling (which pairs share sites and reaches), so a
  distance matrix is enough: in the simulation study simulated S matched
  the data's own per-locus S as closely as two halves of the data's loci
  matched each other.

The simulator is an exact Gillespie simulation of the genealogy of ns
lineages per site (branch lengths, i.e. the expected number of differences
given the genealogy).
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl
from numba import njit
from sklearn.covariance import LedoitWolf


# --------------------------------------------------------------------------
# deme graph
# --------------------------------------------------------------------------
def deme_graph(net, reach_r=None, ell=2.0):
    """
    Demes along every reach of a ResistanceNetwork's network for the sites
    (net._K: nodes are reach ends; the sites are nodes). A reach of length
    L km and resistance r (the model's resistance of the reach: R per km x
    km; default its length, i.e. distance alone) is cut into
    n = max(1, round(L / ell)) steps, and neighbouring demes exchange
    migrants at rate n / r each way, so that the resistance between two
    nodes (the sum of 1 / rate along the path) is the model's resistance.

    Args:
        net: a ResistanceNetwork (attributes _K, _predictors, _lengths,
             _points_snapped).
        reach_r (array, optional): resistance of each reach, in the order of
             net._predictors (as edge_resistances()); default the lengths.
        ell (float): deme spacing in km.

    Returns:
        dict: M (dense symmetric migration rates), site_deme (deme of each
              site, in the order of net._points_snapped), ndemes.
    """
    lengths = np.asarray(net._lengths, float)
    r = lengths if reach_r is None else np.asarray(reach_r, float)
    rkm = dict(zip(net._predictors.index, r / lengths))
    G = net._K
    nodes = list(G.nodes())
    ix = {u: i for i, u in enumerate(nodes)}
    rid_col = net.reachid_col
    len_col = net.length_col
    edges = []
    nd = len(nodes)
    for u, v, d in G.edges(data=True):
        km = float(d[len_col])
        n = max(1, int(round(km / ell)))
        step = rkm[d[rid_col]] * km / n
        chain = [ix[u]] + list(range(nd, nd + n - 1)) + [ix[v]]
        nd += n - 1
        for a, b in zip(chain[:-1], chain[1:]):
            edges.append((a, b, step))
    M = np.zeros((nd, nd))
    for a, b, s in edges:
        M[a, b] += 1.0 / s
        M[b, a] += 1.0 / s
    site_deme = [ix[p] for p in net._points_snapped.keys()]
    return dict(M=M, site_deme=np.asarray(site_deme, np.int64), ndemes=nd)


def expected_T(M, lam):
    """
    Exact expected coalescence times of two lineages that move
    independently with rates M (symmetric) and coalesce at rate lam when in
    the same deme: (L (+) L + lam D) T = 1, with L the graph Laplacian and
    (+) the Kronecker sum.
    """
    d = M.shape[0]
    Lp = sp.csr_matrix(np.diag(M.sum(1)) - M)
    eye = sp.identity(d, format="csr")
    A = sp.kron(Lp, eye) + sp.kron(eye, Lp)
    diag = np.arange(d) * (d + 1)
    D = sp.csr_matrix((np.full(d, lam), (diag, diag)), shape=(d * d, d * d))
    T = spl.spsolve((A + D).tocsc(), np.ones(d * d))
    return T.reshape(d, d)


def expected_linfst(M, site_deme, Nc):
    """Expected linearised FST (upper triangle, site order) at density Nc"""
    T = expected_T(M, 1.0 / Nc)
    Ts = T[np.ix_(site_deme, site_deme)]
    tw = np.diag(Ts)
    tb = (tw[:, None] + tw[None, :]) / 2.0
    return ((Ts - tb) / tb)[np.triu_indices(len(site_deme), 1)]


def calibrate_density(M, site_deme, target, Nc=1000.0, iters=6):
    """Nc at which the median expected linearised FST equals target (in the
    linear regime it is inversely proportional to Nc)"""
    for _ in range(iters):
        med = float(np.median(expected_linfst(M, site_deme, Nc)))
        if med <= 0:
            break
        Nc *= med / target
    return Nc


# --------------------------------------------------------------------------
# simulator
# --------------------------------------------------------------------------
def graph_csr(M):
    nd = M.shape[0]
    indptr = np.zeros(nd + 1, np.int64)
    nbr, rate = [], []
    for a in range(nd):
        js = np.nonzero(M[a])[0]
        nbr += list(js)
        rate += list(M[a, js])
        indptr[a + 1] = len(nbr)
    return (indptr, np.asarray(nbr, np.int64), np.asarray(rate, float),
            M.sum(1).astype(float))


@njit(cache=True)
def _fw_add(tree, i, v):
    n = tree.shape[0] - 1
    i += 1
    while i <= n:
        tree[i] += v
        i += i & (-i)


@njit(cache=True)
def _fw_find(tree, u, logn):
    """smallest slot k with prefix sum(0..k) > u"""
    n = tree.shape[0] - 1
    pos = 0
    step = 1 << logn
    while step > 0:
        nxt = pos + step
        if nxt <= n and tree[nxt] <= u:
            pos = nxt
            u -= tree[nxt]
        step >>= 1
    return pos


@njit(cache=True)
def _fw_build(tree, w, nact):
    tree[:] = 0.0
    for k in range(nact):
        _fw_add(tree, k, w[k])


@njit(cache=True)
def sim_loci(indptr, nbr, rate, outrate, site_deme, ns, lam, nloci, seed):
    """
    Genealogies of ns lineages per site, independently per locus: lineages
    jump between neighbouring demes (rates on the CSR graph), two lineages
    in the same deme coalesce at rate lam. Returns W (loci x sites: summed
    coalescence times of pairs within each site), B (loci x sites x sites:
    summed times of pairs between sites) and the number of migration events.
    """
    np.random.seed(seed)
    S = site_deme.shape[0]
    n0 = S * ns
    nd = outrate.shape[0]
    W = np.zeros((nloci, S))
    B = np.zeros((nloci, S, S))
    logn = 0
    while (1 << (logn + 1)) <= n0:
        logn += 1
    tree = np.zeros(n0 + 1)
    w = np.zeros(n0)
    pos = np.zeros(n0, np.int64)
    head = np.zeros(n0, np.int64)
    tail = np.zeros(n0, np.int64)
    nxt = np.zeros(n0, np.int64)
    site_of = np.zeros(n0, np.int64)
    cnt = np.zeros(nd, np.int64)
    nev = 0
    for loc in range(nloci):
        cnt[:] = 0
        P = 0
        for k in range(n0):
            s = k // ns
            site_of[k] = s
            d = site_deme[s]
            pos[k] = d
            P += cnt[d]
            cnt[d] += 1
            head[k] = k
            tail[k] = k
            nxt[k] = -1
            w[k] = outrate[d]
        nact = n0
        _fw_build(tree, w, nact)
        t = 0.0
        since = 0
        while nact > 1:
            since += 1
            if since > 200000:
                _fw_build(tree, w, nact)
                since = 0
            Rm = 0.0
            i = nact
            while i > 0:
                Rm += tree[i]
                i -= i & (-i)
            Rc = lam * P
            tot = Rm + Rc
            t += -np.log(np.random.random()) / tot
            u = np.random.random() * tot
            if u < Rc:
                v = np.random.random() * P
                acc = 0.0
                dsel = -1
                for d in range(nd):
                    c = cnt[d]
                    if c >= 2:
                        acc += c * (c - 1) / 2.0
                        if v < acc:
                            dsel = d
                            break
                if dsel < 0:
                    for d in range(nd - 1, -1, -1):
                        if cnt[d] >= 2:
                            dsel = d
                            break
                c = cnt[dsel]
                ia = np.random.randint(c)
                ib = np.random.randint(c - 1)
                if ib >= ia:
                    ib += 1
                a = -1
                b = -1
                j = 0
                for k in range(nact):
                    if pos[k] == dsel:
                        if j == ia:
                            a = k
                        elif j == ib:
                            b = k
                        j += 1
                x = head[a]
                while x != -1:
                    sx = site_of[x]
                    y = head[b]
                    while y != -1:
                        sy = site_of[y]
                        if sx == sy:
                            W[loc, sx] += t
                        else:
                            B[loc, sx, sy] += t
                            B[loc, sy, sx] += t
                        y = nxt[y]
                    x = nxt[x]
                nxt[tail[a]] = head[b]
                tail[a] = tail[b]
                P -= c - 1
                cnt[dsel] -= 1
                last = nact - 1
                if b != last:
                    _fw_add(tree, b, w[last] - w[b])
                    pos[b] = pos[last]
                    head[b] = head[last]
                    tail[b] = tail[last]
                    w[b] = w[last]
                _fw_add(tree, last, -w[last])
                w[last] = 0.0
                nact -= 1
            else:
                k = _fw_find(tree, u - Rc, logn)
                if k >= nact:
                    k = nact - 1
                d = pos[k]
                r = np.random.random() * outrate[d]
                acc = 0.0
                dn = nbr[indptr[d + 1] - 1]
                for e in range(indptr[d], indptr[d + 1]):
                    acc += rate[e]
                    if r < acc:
                        dn = nbr[e]
                        break
                P -= cnt[d] - 1
                cnt[d] -= 1
                P += cnt[dn]
                cnt[dn] += 1
                pos[k] = dn
                _fw_add(tree, k, outrate[dn] - w[k])
                w[k] = outrate[dn]
                nev += 1
    return W, B, nev


# --------------------------------------------------------------------------
# jackknife covariances
# --------------------------------------------------------------------------
def _jackknife(full, loo):
    """Ledoit-Wolf covariance of the estimate from leave-one-out values
    (L x pairs): pseudo-values L full - (L - 1) loo"""
    L = loo.shape[0]
    z = L * full[None] - (L - 1) * loo
    lw = LedoitWolf().fit(z)
    return lw.covariance_ / L, float(lw.shrinkage_)


def cov_from_times(W, B, ns):
    """Covariance of Hudson's linearised FST from simulated per-locus
    coalescence times (sim_loci), jackknifed over loci"""
    W = np.asarray(W, float)
    B = np.asarray(B, float)
    n = W.shape[1]
    iu = np.triu_indices(n, 1)
    npw, npb = ns * (ns - 1) / 2.0, float(ns * ns)

    def lin(Ws, Bs):
        pw = Ws / npw
        pb = Bs / npb
        pwm = (pw[..., :, None] + pw[..., None, :]) / 2.0
        return ((pb - pwm) / pwm)[..., iu[0], iu[1]]
    Wt, Bt = W.sum(0), B.sum(0)
    full = lin(Wt, Bt)
    S, lam = _jackknife(full, lin(Wt[None] - W, Bt[None] - B))
    return S, full, lam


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


def _sim_chunk(args):
    """sim_loci for one chunk of loci (a worker process)"""
    W, B, _ = sim_loci(*args)
    return W, B


def simulated_cov(net, target, reach_r=None, loci=4000, ns=10, seed=7,
                  ell=None, max_demes=300, procs=1, verbose=False):
    """
    S simulated on the network (distance alone unless reach_r is given),
    with the coalescent density set so that the median expected linearised
    FST equals target (the data's median distance).

    Args:
        net: ResistanceNetwork.
        target (float): median of the observed genetic distances.
        reach_r (array, optional): resistance of each reach (default
            lengths: distance alone).
        loci (int): simulated loci.
        ns (int): lineages per site.
        seed (int): random seed.
        ell (float, optional): deme spacing (km); default 2 km, coarser for
            large networks (river km / max_demes), since the simulation's
            time grows with the number of demes.
        procs (int): processes; loci are split among them (each chunk with
            its own seed).

    Returns:
        tuple: (S, Nc)
    """
    import time
    if not np.isfinite(target) or target <= 0:
        target = 0.05
    seed = int(seed) % (2 ** 31 - 1)    # numpy's seeds are 32-bit
    total = float(np.sum(net._lengths))
    if ell is None:
        ell = max(2.0, total / max_demes)
    b = deme_graph(net, reach_r, ell=ell)
    Nc = calibrate_density(b["M"], b["site_deme"], target)
    procs = max(1, min(int(procs), loci // 50 or 1))
    if verbose:
        print(f"Simulating the noise covariance: {loci} loci, {ns} lineages "
              f"per site, {b['ndemes']} demes ({ell:.3g} km), density "
              f"{Nc:.0f}, {procs} process(es)", flush=True)
    t0 = time.time()
    indptr, nbr, rate, outrate = graph_csr(b["M"])
    lam = 1.0 / Nc
    sd = b["site_deme"]
    if procs == 1:
        W, B, _ = sim_loci(indptr, nbr, rate, outrate, sd, ns, lam, loci,
                           seed)
    else:
        from concurrent.futures import ProcessPoolExecutor
        from multiprocessing import get_context
        sizes = [len(c) for c in np.array_split(np.arange(loci), procs)]
        jobs = [(indptr, nbr, rate, outrate, sd, ns, lam, n, seed + 7919 * k)
                for k, n in enumerate(sizes)]
        with ProcessPoolExecutor(procs, mp_context=get_context("spawn")) as ex:
            res = list(ex.map(_sim_chunk, jobs))
        W = np.concatenate([r[0] for r in res])
        B = np.concatenate([r[1] for r in res])
    if verbose:
        print(f"  simulated in {time.time() - t0:.0f} s", flush=True)
    S, _, _ = cov_from_times(W, B, ns)
    return S, Nc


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
