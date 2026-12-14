"""
The network likelihood: MLPE's linear mixed model of pairwise genetic
distance on a model's resistance distance, with the noise structure of a
river network.

    y = b0 + b1 x(model) + e,
    Var(e) = s2 (S + tau Z Z' + eta A D A')

* Z Z' (pairs sharing a site; tau) is MLPE's site effect;
* A D A' is the reach effect: A is the pairs x reaches incidence of the
  path between each pair of sites and D = diag(r / mean r), r the model's
  resistance of each reach, so each reach adds drift in proportion to its
  resistance to every pair whose path crosses it (eta);
* S is the sampling covariance of the distances (noise_cov: simulated on
  the network, or from per-locus terms); S = I gives MLPE plus the reach
  effect alone.

With S = I and eta = 0 this is MLPE (tau = rho / (1 - 2 rho)). x is the
model's pairwise resistance distance (A r), centred and scaled. AIC counts
b0, b1, s2, tau, eta and the resistance surface's parameters.

The scorers evaluate a model given as {variable: (weight, transform,
shape)} and the maximum resistance K, through the network's own
edge_resistances(), so the surface is ResistNet's resistance model exactly.
"""
import numpy as np
from scipy.optimize import minimize

from resistnet.MLPE import gls_edge

LIKELIHOODS = ("reach", "simulated", "locus")


def design(r):
    x = (r - r.mean()) / r.std()
    return np.column_stack((np.ones_like(x), x))


class Scorer:
    """MLPE + reach effect (S = I); (tau, eta) warm-started between
    models"""

    k0 = 5      # b0, b1, s2, tau, eta

    def __init__(self, net):
        self.net = net
        self.cols = list(net._predictors.columns)
        Y = np.asarray(net._gendist, float)
        npop = Y.shape[0]
        iu = np.triu_indices(npop, 1)
        y = Y[iu]
        A = np.asarray(net._inc, float)
        Z = np.zeros((len(y), npop))
        Z[np.arange(len(y)), iu[0]] = 1
        Z[np.arange(len(y)), iu[1]] = 1
        self.y, self.A, self.Z = y, A, Z
        self._white(None)
        self.n, self.nz = len(y), npop
        self.th = np.array([np.log(0.1), np.log(1e-3)])
        self.lengths = np.asarray(net._lengths, float)
        self.nev = 0
        self.fixed = None   # (log tau, log eta) held fixed, or None
        self.half_logdet = 0.0
        # maximum resistance per km: fitted up to max_resist, or fixed
        self.fixK = getattr(net, "fix_resist", None)
        self.maxK = float(getattr(net, "max_resist", 1000.0))

    def _white(self, Lci):
        """cross-products of the (whitened) design pieces"""
        w = (lambda M: M) if Lci is None else (lambda M: Lci @ M)
        self.Lci = Lci
        self.yw, self.Zw, self.Aw = w(self.y), w(self.Z), w(self.A)
        self.ZZw = self.Zw.T @ self.Zw
        self.ZAw = self.Zw.T @ self.Aw
        self.AAw = self.Aw.T @ self.Aw
        self.Zyw, self.Ayw = self.Zw.T @ self.yw, self.Aw.T @ self.yw
        self.yyw = float(self.yw @ self.yw)
        # the whitened intercept: with Aw, gives the whitened design of any
        # model without the n x n product (see parts())
        self.w1 = w(np.ones(len(self.y)))

    def parts(self, e):
        d = np.sqrt(e / e.mean())
        r = self.A @ e
        mu, sd = r.mean(), r.std()
        # whitened design(r): Lci [1, (A e - mu) / sd] = [w1, (Aw e -
        # mu w1) / sd], an n x reaches product instead of n x n
        Xw = np.column_stack((self.w1, (self.Aw @ e - mu * self.w1) / sd))
        nz = self.nz
        m = nz + len(e)
        G = np.empty((m, m))
        G[:nz, :nz] = self.ZZw
        G[:nz, nz:] = self.ZAw * d[None, :]
        G[nz:, :nz] = G[:nz, nz:].T
        G[nz:, nz:] = self.AAw * np.outer(d, d)
        UX = np.vstack((self.Zw.T @ Xw, d[:, None] * (self.Aw.T @ Xw)))
        Uy = np.r_[self.Zyw, d * self.Ayw]
        return dict(G=G, UX=UX, Uy=Uy, XX=Xw.T @ Xw, Xy=Xw.T @ self.yw,
                    yy=self.yyw, nz=nz, n=self.n, p=Xw.shape[1])

    def llf(self, e, full=False):
        """log-likelihood of the reach resistances e, (tau, eta) at their
        ML values (or held at self.fixed)"""
        P = self.parts(np.asarray(e, float))
        if self.fixed is not None and not full:
            self.nev += 1
            try:
                return gls_edge(P, np.exp(self.fixed[0]),
                                np.exp(self.fixed[1]))[2] - self.half_logdet
            except np.linalg.LinAlgError:
                return -1e12

        def nll(th):
            try:
                return -gls_edge(P, np.exp(th[0]), np.exp(th[1]))[2]
            except np.linalg.LinAlgError:
                return 1e12
        b = [(np.log(1e-8), np.log(1e4))] * 2
        starts = [self.th]
        if full:
            starts += [np.array([np.log(0.1), np.log(1e-3)]),
                       np.array([np.log(0.1), np.log(0.1)])]
        best = None
        for s in starts:
            o = minimize(nll, s, method="L-BFGS-B", bounds=b)
            if best is None or o.fun < best.fun:
                best = o
        self.th = best.x
        self.nev += 1
        return -best.fun - self.half_logdet

    def ind(self, spec, K):
        """ResistNet's model vector from {variable: (w, t, s)} and K"""
        ind = []
        for v in self.cols:
            if v in spec:
                w, t, s = spec[v]
                ind += [1, float(w), int(t), float(s)]
            else:
                ind += [0, 1.0, 0, 1.0]
        return ind + [float(K if self.fixK is None else self.fixK)]

    def resistances(self, spec, K):
        if not spec:
            return self.lengths
        # the array path where the network has it (the same values as
        # edge_resistances(), without pandas' overhead)
        er = getattr(self.net, "edge_resistances_array", None)
        e = (er or self.net.edge_resistances)(self.ind(spec, K))
        if e is None:
            return None
        e = np.asarray(e, float)
        if not np.all(np.isfinite(e)) or e.min() <= 0:
            return None
        return e

    def aic(self, spec, K, full=False):
        """AIC (lower is better), the surface's parameters counted"""
        e = self.resistances(spec, K)
        if e is None:
            return 1e12
        kp = self.net.surface_parameters(self.ind(spec, K)) if spec else 0
        return -2 * self.llf(e, full) + 2 * self.k0 + 2 * kp

    def variance_parameters(self):
        return dict(tau=float(np.exp(self.th[0])),
                    eta=float(np.exp(self.th[1])))


class ScorerCov(Scorer):
    """MLPE + reach effect on top of a noise covariance S (scaled to mean
    variance 1): whitening by chol(S) once turns it into Scorer's structure
    with I replaced by S"""

    def __init__(self, net, S):
        super().__init__(net)
        S = np.asarray(S, float)
        if S.shape != (self.n, self.n):
            raise ValueError(f"noise covariance is {S.shape}, expected "
                             f"({self.n}, {self.n}) for {self.nz} sites")
        Sn = S / np.mean(np.diag(S))
        Lc = np.linalg.cholesky(Sn)
        self._white(np.linalg.inv(Lc))
        self.half_logdet = float(np.log(np.diag(Lc)).sum())


def make_scorer(net, likelihood="locus", components=None, verbose=True):
    """
    The scorer of a likelihood:

    * "locus": S, the noise covariance of the pairwise distances, measured
      from per-locus terms (components: dict pops, num, den[, blocks], e.g.
      noise_cov.read_components() or noise_cov.vcf_components());
    * "reach": MLPE + reach effect (S = I), distance matrix only.

    Returns:
        tuple: (scorer, info dict)
    """
    from resistnet import noise_cov as nc
    if likelihood == "reach":
        return Scorer(net), dict(likelihood="reach")
    if likelihood == "locus":
        if components is None:
            raise ValueError("the locus likelihood needs per-locus terms "
                             "(--locus_components, or --vcf)")
        names = nc.site_order(net)
        S, full, lam = nc.locus_cov(components, names)
        y = Scorer(net).y
        r = float(np.corrcoef(full, y)[0, 1])
        if verbose:
            nl = np.asarray(components["num"]).shape[0]
            print(f"Noise covariance from {nl} loci (Ledoit-Wolf "
                  f"shrinkage {lam:.3f}); their pooled "
                  f"linearised FST vs the distance matrix: r {r:.4f}",
                  flush=True)
            if r < 0.99:
                print("  Warning: the per-locus terms do not reproduce the "
                      "distance matrix closely (another distance, or other "
                      "data?); S is used as the noise structure all the "
                      "same.", flush=True)
        return ScorerCov(net, S), dict(likelihood="locus", shrinkage=lam,
                                       r_components=r)
    raise ValueError(f"unknown likelihood {likelihood}")
