"""
Stepwise selection of a resistance model's variables under the network
likelihood (network_likelihood).

A model is a set of variables, each with a weight, transform and shape, and
the maximum resistance K. Selection minimises the criterion

    AIC + thr x (number of variables)

so a variable must improve the AIC by at least thr to enter and cost at
least thr to leave (thr 6 by default: with ten or so candidate variables,
the best spurious one gains 4 to 6 AIC by chance in about one dataset in
eight, even under a calibrated likelihood; in the simulation study true
variables cost 20 to 120 to drop).

Each candidate model is fitted directly: log weights, log shapes and log K
by bounded Powell from warm starts (a drop from the current model without
the variable, an add from the current model plus the new variable at each
transform, screened on its own parameters, the best two then polished in
full), with the variance parameters (tau, eta) alternated with the surface's;
transforms are re-chosen by coordinate search after every accepted step.
The search runs from two starts, the TPE search's best model and distance
alone, first at a low threshold (2), then each end at thr, and keeps the
selection with the lower criterion. Each run is backward and forward steps
until neither applies, then swaps (each selected variable replaced by one of
its likely stand-ins), then a two-move check: two variables dropped together
(a pair can each cost more than thr to drop and less than 2 thr together;
only when the Ricker family is searched, see pair_drop()), or a variable
dropped and another swapped (a stand-in can be held in place by an extra
variable when neither move helps alone); and then, if nothing
else applies, a pair add: two variables added together (two variables can
each fail to gain thr when added alone yet gain more than 2 thr together;
in the simulations, forest and GDP each gained nothing alone, from distance
alone or from a stand-in, and 20 to 40 AIC together).

When the transformations searched exclude the Ricker family (the default,
--transforms monotone), a hump check follows (hump_check()): each candidate's
AIC gain with a humped (Ricker-family) transformation, added to the
selected model or in place of a selected variable's own. Where a gain is at
least thr, the selection is rerun with the Ricker family added
(rerun_with_humps(), unless run_selection's hump_rerun is off), from the
selected model with that humped form and from distance alone, and the
rerun's selection is kept if its criterion is lower.

The selection also lists the close alternatives: every other set of
variables fitted during the search whose criterion is within ALT of the
selection's (no extra fits). With few sites or few loci, a pair of true
variables can lose to distance alone or to one correlated stand-in by a
small margin; the list shows when the data do not separate the selection
from such models.
"""
import json
import time

import numpy as np
from scipy.optimize import minimize

TRANS = range(9)
RICKER = (1, 2, 3, 4)   # the Ricker family: humped (or U-shaped) forms
LW = (np.log(1e-3), 0.0)            # log weight
LS = (0.0, np.log(15.0))            # log shape
LK = (np.log(1.0001), np.log(1000.0))   # log K (upper: the network's
#                                         max_resist)
EPS = 0.1   # an accepted move must lower the criterion by at least this
NREF = 3    # candidates whose transforms are re-searched before a decision
ALT = 4.0   # close alternatives: other models within this of the
#             selection's criterion
LA = 2.0    # two-move check for variables whose drop costs < thr + LA
NPAIR = 8   # pair-add candidates whose transforms are re-searched


class Model:
    def __init__(self, spec, K, aic):
        self.spec = {v: tuple(x) for v, x in spec.items()}
        self.K, self.aic = float(K), float(aic)

    def vars(self):
        return tuple(sorted(self.spec))

    def dump(self):
        return dict(vars=list(self.vars()), aic=round(self.aic, 3),
                    K=round(self.K, 3),
                    spec={v: [round(x[0], 4), int(x[1]), round(x[2], 3)]
                          for v, x in self.spec.items()})


def _quiet(s):
    return None


def polish(sc, spec, K, free=None, maxfev=3000):
    """Bounded Powell over log weights, log shapes (of free variables,
    default all) and log K, transforms fixed, alternating with the variance
    parameters. Returns the best Model (full score)."""
    vs = sorted(spec)
    if not vs:
        return Model({}, 1.0, sc.aic({}, 1.0, full=True))
    fv = vs if free is None else list(free)
    useW = len(vs) > 1
    x0, bnd = [], []
    for v in fv:
        w, t, s = spec[v]
        if useW:
            x0.append(np.clip(np.log(max(w, 1e-3)), *LW))
            bnd.append(LW)
        x0.append(np.clip(np.log(max(s, 1.0)), *LS))
        bnd.append(LS)
    fitK = getattr(sc, "fixK", None) is None
    if fitK:
        lk = (LK[0], np.log(max(getattr(sc, "maxK", 1000.0), 1.001)))
        x0.append(np.clip(np.log(max(K, 1.0001)), *lk))
        bnd.append(lk)

    def unpack(x):
        sp = dict(spec)
        i = 0
        for v in fv:
            w, t, s = spec[v]
            if useW:
                w = float(np.exp(x[i]))
                i += 1
            s = float(np.exp(x[i]))
            i += 1
            sp[v] = (w, t, s)
        mx = max(sp[v][0] for v in sp) if useW else 1.0
        sp = {v: ((x_[0] / mx) if useW else 1.0, x_[1], x_[2])
              for v, x_ in sp.items()}
        return sp, (float(np.exp(x[-1])) if fitK else float(K))

    def f(x):
        return sc.aic(*unpack(x))
    x = np.asarray(x0, float)
    a = sc.aic(*unpack(x), full=True)
    for _ in range(4):
        sc.fixed = sc.th.copy()
        try:
            o = minimize(f, x, method="Powell", bounds=bnd,
                         options=dict(xtol=1e-3, ftol=1e-5, maxfev=maxfev))
        finally:
            sc.fixed = None
        a1 = sc.aic(*unpack(o.x), full=True)
        if a1 < a - 1e-6:
            x, gain, a = o.x, a - a1, a1
            if gain < 0.01:
                break
        else:
            break
    sp, k = unpack(x)
    m = Model(sp, k, a)
    seen = getattr(sc, "seen", None)
    if seen is not None:    # select(): every set of variables fitted
        key = m.vars()
        if key not in seen or m.aic < seen[key].aic:
            seen[key] = m
    return m


def codes(sc):
    """The transformation codes searched: the scorer's transforms (set by
    run_selection from --transforms), or all (0-8)"""
    return getattr(sc, "transforms", None) or TRANS


def tsearch(sc, m, log=_quiet):
    """Coordinate search over each variable's transform."""
    improved = True
    while improved and m.spec:
        improved = False
        for v in sorted(m.spec):
            best = m
            for t in codes(sc):
                if t == m.spec[v][1]:
                    continue
                for s0 in (1.5, 6.0):
                    sp = dict(m.spec)
                    sp[v] = (m.spec[v][0], t, s0)
                    c = polish(sc, sp, m.K, free=[v], maxfev=400)
                    if c.aic < best.aic - 1e-6:
                        best = c
            if best is not m:
                best = polish(sc, best.spec, best.K)
                if best.aic < m.aic - 1e-3:
                    log(f"  transform {v}: {m.spec[v][1]} -> "
                        f"{best.spec[v][1]}  AIC {best.aic - m.aic:+.2f}")
                    m = best
                    improved = True
    return m


def add_var(sc, m, v):
    """Best model m + v: each transform screened (v's weight, shape and
    K), the two best polished in full."""
    w0 = 0.2 * (max(x[0] for x in m.spec.values()) if m.spec else 1.0)
    cands = []
    for t in codes(sc):
        for s0 in (1.5, 6.0):
            sp = dict(m.spec)
            sp[v] = (w0, t, s0)
            K0 = m.K if m.spec else 10.0
            cands.append(polish(sc, sp, K0, free=[v], maxfev=400))
    cands.sort(key=lambda c: c.aic)
    best = None
    for c in cands[:2]:
        p = polish(sc, c.spec, c.K)
        if best is None or p.aic < best.aic:
            best = p
    return best


def criterion(m, thr):
    return m.aic + thr * len(m.spec)


def refine(sc, res, n, cache):
    """Re-search all transforms of the n best candidate models (by AIC)
    before a step is decided: a candidate that needs an existing variable's
    transform changed is otherwise undervalued."""
    for v in sorted(res, key=lambda u: res[u].aic)[:n]:
        r = tsearch(sc, res[v])
        if r.aic < res[v].aic:
            res[v] = r
        k = res[v].vars()
        if k not in cache or res[v].aic < cache[k].aic:
            cache[k] = res[v]
    return res


def stepwise(sc, m, V, thr, log, cache, runners):
    """Greedy minimisation of AIC + thr per variable: backward (the best
    drop, if it raises the AIC by less than thr) then forward (the best
    add, if it lowers the AIC by more than thr) until neither applies.
    Returns the model, the path and the last forward screen ({variable:
    model with it added}); runners[v] = the 2 runners-up when v was
    added."""
    path = [dict(step="start", **m.dump())]
    last = {}
    while True:
        moved = False
        if m.spec:
            res = {}
            for v in sorted(m.spec):
                sp = {u: x for u, x in m.spec.items() if u != v}
                key = tuple(sorted(sp))
                r = polish(sc, sp, m.K)
                if key in cache and cache[key].aic < r.aic:
                    r = cache[key]
                cache[key] = r
                res[v] = r
            res = refine(sc, res, 2, cache)
            v = min(res, key=lambda u: res[u].aic)
            d = res[v].aic - m.aic
            others = {u: round(res[u].aic - m.aic, 2) for u in res if u != v}
            path.append(dict(step="-", var=v, delta=round(d, 2),
                             others=others))
            if d < thr - EPS:
                log(f"-{v}: AIC {d:+.2f} dropped (others {others})")
                m = tsearch(sc, res[v], log)
                path.append(dict(step="now", **m.dump()))
                continue
            log(f"-{v}: AIC {d:+.2f} kept (others {others})")
        res = {}
        for v in V:
            if v in m.spec:
                continue
            key = tuple(sorted(list(m.spec) + [v]))
            r = add_var(sc, m, v)
            if key in cache and cache[key].aic < r.aic:
                r = cache[key]
            cache[key] = r
            res[v] = r
        res = refine(sc, res, NREF, cache)
        last = res
        if res:
            v = min(res, key=lambda u: res[u].aic)
            d = res[v].aic - m.aic
            others = {u: round(res[u].aic - m.aic, 2) for u in res if u != v}
            path.append(dict(step="+", var=v, delta=round(d, 2),
                             others=others))
            if d < -thr - EPS:
                log(f"+{v}: AIC {d:+.2f} added (others {others})")
                runners[v] = sorted(others, key=others.get)[:2]
                m = tsearch(sc, res[v], log)
                path.append(dict(step="now", **m.dump()))
                moved = True
            else:
                log(f"+{v}: AIC {d:+.2f} not added (others {others})")
        if not moved:
            return m, path, last


def pair_drop(sc):
    """Whether the two-move check drops two variables together: only when
    the Ricker family is among the transformations searched (--transforms
    all, or the hump rerun). In the simulation study the pair drop decided
    the result only where both starts ended holding the pair: with all nine
    transformations in 3 of 97 datasets at 50 sites (two false pairs
    removed, one true pair lost); with the monotone set never at 50 sites
    (97 datasets, 48 more with misspecified data) and in 2 of 150 at 10-34
    sites, both times losing the true pair (forest + GDP or population,
    joint cost 8-12 against the 12 the criterion asks of two variables)."""
    return bool(set(codes(sc)) & set(RICKER))


def lookahead(sc, m, V, thr, log, cache, corr):
    """Two-move check at the end of a search: (1) each pair of variables
    dropped together (two variables can each cost more than thr to drop
    but less than 2 thr together: a pair fitting the same noise; only when
    pair_drop(sc)); (2) for each variable whose drop costs less than
    thr + LA, drop it, then try each remaining variable's 2 most correlated
    replacements (a stand-in held in place by an extra variable). The best
    such model is returned if it lowers the criterion by at least EPS."""
    if len(m.spec) < 2:
        return None
    cur = criterion(m, thr)
    best = None
    vs = sorted(m.spec)
    if pair_drop(sc):
        pairs = {}
        for i, v in enumerate(vs):
            for u in vs[i + 1:]:
                sp = {x: y for x, y in m.spec.items() if x not in (u, v)}
                key = tuple(sorted(sp))
                c = cache.get(key) or polish(sc, sp, m.K)
                cache.setdefault(key, c)
                pairs[(v, u)] = c
        pairs = refine(sc, pairs, 2, cache)
        (v, u), c = min(pairs.items(), key=lambda kv: kv[1].aic)
        log(f"two-move check: -{v} -{u} (cost {c.aic - m.aic:+.2f}): "
            f"criterion {criterion(c, thr) - cur:+.2f}")
        if criterion(c, thr) < cur - EPS:
            best = c
    for v in vs:
        sp = {x: y for x, y in m.spec.items() if x != v}
        key = tuple(sorted(sp))
        b = cache.get(key) or polish(sc, sp, m.K)
        cache.setdefault(key, b)
        if b.aic - m.aic >= thr + LA:
            continue
        cands = {}
        for u in sorted(b.spec):
            out = [w for w in V if w not in b.spec and w != v]
            for w in sorted(out, key=lambda w: -abs(corr.loc[u, w]))[:2]:
                sp2 = {x: y for x, y in b.spec.items() if x != u}
                k2 = tuple(sorted(sp2))
                base = cache.get(k2) or polish(sc, sp2, b.K)
                cache.setdefault(k2, base)
                cands[(u, w)] = add_var(sc, base, w)
        if not cands:
            continue
        cands = refine(sc, cands, 2, cache)
        (u, w), c = min(cands.items(), key=lambda kv: kv[1].aic)
        log(f"two-move check: -{v} (cost {b.aic - m.aic:+.2f}), -{u} +{w}: "
            f"criterion {criterion(c, thr) - cur:+.2f}")
        if criterion(c, thr) < cur - EPS and (
                best is None or criterion(c, thr) < criterion(best, thr)):
            best = c
    if best is not None:
        log(f"two-move check taken: {list(best.vars())} AIC {best.aic:.2f}")
    return best


def pair_add(sc, m, V, thr, log, cache, last, thr_final=None):
    """Two variables added together, the forward counterpart of the
    two-move check's pair drop: two variables can each fail to lower the
    AIC by thr when added alone, yet lower it by more than 2 thr together.
    Each pair of unselected variables is fitted once from the two
    variables' fits in the last forward screen (last: {variable: model
    with it added}), and the NPAIR best have their transforms re-searched;
    each of these is also tried with one of m's variables dropped (a
    stand-in the pair replaces). The best of these by the criterion at
    thr_final (the selection's threshold, also in its first, lower-
    threshold stage, so that a pair add cannot grow a model with weak
    pairs) is returned if it lowers that criterion by at least EPS; it then
    also lowers the criterion at thr <= thr_final (it has more variables
    than m)."""
    tf = thr if thr_final is None else max(thr, thr_final)
    out = [v for v in V if v not in m.spec and v in last]
    if len(out) < 2:
        return None
    res = {}
    for i, a in enumerate(out):
        for b in out[i + 1:]:
            sp = dict(m.spec)
            sp[a], sp[b] = last[a].spec[a], last[b].spec[b]
            key = tuple(sorted(sp))
            c = cache.get(key)
            if c is None:
                c = polish(sc, sp, max(last[a].K, last[b].K))
                cache[key] = c
            res[(a, b)] = c
    res = refine(sc, res, NPAIR, cache)
    cands = {}
    for (a, b) in sorted(res, key=lambda x: res[x].aic)[:NPAIR]:
        c = res[(a, b)]
        cands[(a, b, None)] = c
        for u in sorted(m.spec):
            sp = {x: y for x, y in c.spec.items() if x != u}
            key = tuple(sorted(sp))
            d = cache.get(key)
            if d is None:
                d = polish(sc, sp, c.K)
                cache[key] = d
            cands[(a, b, u)] = d
    (a, b, u), c = min(cands.items(), key=lambda kv: criterion(kv[1], tf))
    d = criterion(c, tf) - criterion(m, tf)
    log(f"pair add: +{a} +{b}" + (f" -{u}" if u else "")
        + f" (AIC {c.aic - m.aic:+.2f}): criterion at {tf:g} {d:+.2f} "
        + ("taken" if d < -EPS else "not taken"))
    return c if d < -EPS else None


def search(sc, m, V, thr, log, cache, corr, thr_final=None):
    """stepwise(), then swaps: each selected variable u replaced by each of
    its candidates (the 2 variables most correlated with it over the
    reaches, the 2 runners-up when it was added, the 2 best of the last
    forward screen), from the model without u; the best swap is taken if it
    lowers the AIC by more than 0.5 and the stepwise search resumes; then
    the two-move check; then the pair add (also from distance alone;
    judged at thr_final, the selection's threshold). Every accepted move
    lowers the criterion, so the search ends."""
    path = []
    runners = {}
    while True:
        m, p, last = stepwise(sc, m, V, thr, log, cache, runners)
        path += p
        if m.spec:
            c = _swaps_and_lookahead(sc, m, V, thr, log, cache, corr, last,
                                     runners, path)
            if c is not None:
                m = c
                continue
        c = pair_add(sc, m, V, thr, log, cache, last, thr_final)
        if c is not None:
            path.append(dict(step="pair_add", **c.dump()))
            m = tsearch(sc, c, log)
            continue
        return m, path


def _swaps_and_lookahead(sc, m, V, thr, log, cache, corr, last, runners,
                         path):
    """search()'s swaps, then the two-move check: the model taken (the
    search resumes from it), or None."""
    top = sorted(last, key=lambda v: last[v].aic)[:2]
    sw = {}
    for u in sorted(m.spec):
        out = [v for v in V if v not in m.spec]
        cor = sorted(out, key=lambda v: -abs(corr.loc[u, v]))[:2]
        cands = list(dict.fromkeys(cor + runners.get(u, []) + top))
        cands = [v for v in cands if v in out]
        sp = {x: y for x, y in m.spec.items() if x != u}
        key = tuple(sorted(sp))
        base = cache.get(key) or polish(sc, sp, m.K)
        for v in cands:
            c = add_var(sc, base, v)
            k2 = c.vars()
            if k2 in cache and cache[k2].aic < c.aic:
                c = cache[k2]
            cache[k2] = c
            sw[(u, v)] = c
    if not sw:
        return None
    sw = refine(sc, sw, NREF, cache)
    path.append(dict(step="swaps", base=list(m.vars()),
                     all={f"{a}->{b}": round(sw[(a, b)].aic - m.aic, 2)
                          for (a, b) in sorted(sw)}))
    u, v = min(sw, key=lambda x: sw[x].aic)
    c = sw[(u, v)]
    d = c.aic - m.aic
    path.append(dict(step="swap", out=u, inn=v, delta=round(d, 2)))
    if d < -0.5:
        log(f"swap -{u} +{v}: AIC {d:+.2f} taken")
        m = tsearch(sc, c, log)
        path.append(dict(step="now", **m.dump()))
        return m
    log(f"swap -{u} +{v}: AIC {d:+.2f} not taken")
    c = lookahead(sc, m, V, thr, log, cache, corr)
    if c is not None:
        path.append(dict(step="lookahead", **c.dump()))
        return tsearch(sc, c, log)
    return None


THR0 = 2.0  # the first stage's threshold
LADDER = ()  # intermediate thresholds between THR0 and the final one
#              (none: the study's validated selections went from 2 to 6)


def rethreshold(sc, m, V, thr, log, corr):
    """
    From a selection made at a lower threshold, the selection at thr:
    drop the weakest variable while dropping it raises the AIC by less than
    thr; after any drop, search() at thr (steps, swaps, the two-move
    check); without a drop, only the two-move check (the lower threshold's
    end admitted no add at its own threshold, so none at thr).
    """
    cache = {}
    path = []
    m = polish(sc, m.spec, m.K) if m.spec else m
    dropped = False
    while m.spec:
        res = {v: polish(sc, {u: x for u, x in m.spec.items() if u != v},
                         m.K) for v in sorted(m.spec)}
        res = refine(sc, res, 2, cache)
        v = min(res, key=lambda u: res[u].aic)
        d = res[v].aic - m.aic
        path.append(dict(step="-", var=v, delta=round(d, 2)))
        if d < thr - EPS:
            log(f"-{v}: AIC {d:+.2f} dropped")
            m = tsearch(sc, res[v], log)
            dropped = True
            continue
        log(f"-{v}: AIC {d:+.2f} kept")
        break
    if dropped:
        m, p = search(sc, m, V, thr, log, cache, corr)
        path += p
    else:
        c = lookahead(sc, m, V, thr, log, cache, corr)
        if c is not None:
            m, p = search(sc, tsearch(sc, c, log), V, thr, log, cache, corr)
            path += [dict(step="lookahead", **c.dump())] + p
    return m, path


def select(sc, start_spec, start_K, variables=None, thr=6.0, log=print):
    """
    Stepwise selection in two stages (as validated in the simulation
    study): at threshold THR0 (2) from two starts, the given model (e.g.
    the TPE search's best) and distance alone; then each end
    re-thresholded (rethreshold()) at thr, and the selection with the lower
    criterion at thr kept (ties: the end with the lower criterion at
    THR0).
    The low first threshold lets a forward search take a first small step
    (e.g. one of two variables that matter mostly together), which a search
    at 6 from distance alone would not take.

    Args:
        sc: a network_likelihood scorer.
        start_spec (dict): {variable: (weight, transform, shape)}.
        start_K (float): its maximum resistance.
        variables (list, optional): candidate variables (default all of the
            network's).
        thr (float): AIC threshold per variable of the selection.
        log (callable): progress messages.

    Returns:
        dict: selected Model ("model"), the start it came from
              ("from_start"), both first-stage ends ("ends") and their
              selections at thr ("finals"; one if both ends have the same
              variables), the paths, each stage's selection, the drop
              cost of each selected variable and the close alternatives
              (alternatives()).
    """
    V = list(variables) if variables is not None else list(sc.cols)
    t0 = time.time()

    def lg(s):
        log(f"[{time.time() - t0:6.0f}s] {s}")
    sc.seen = {}
    try:
        res = _select(sc, start_spec, start_K, V, thr, lg)
    finally:
        seen, sc.seen = sc.seen, None
    alt = res["alternatives"] = alternatives(res["model"], seen, thr)
    if alt:
        more = f"; and {len(alt) - 8} more" if len(alt) > 8 else ""
        lg(f"close alternatives (criterion within {ALT:g} of the "
           f"selection's): " + "; ".join(
               f"{' + '.join(a['vars']) or 'distance alone'} "
               f"({a['delta']:+.2f})" for a in alt[:8]) + more)
    res["seconds"] = round(time.time() - t0)
    return res


def alternatives(m, seen, thr, within=None):
    """The other sets of variables fitted during a selection whose
    criterion (AIC + thr per variable) is within `within` (default ALT) of
    the selected model m's: [{vars, aic, delta}], by delta; each set at its
    lowest AIC seen (an upper bound on its best fit). The reference is the
    lower of m's criterion and its own set's lowest seen."""
    within = ALT if within is None else within
    own = seen.get(m.vars())
    ref = criterion(m, thr) if own is None else min(
        criterion(m, thr), criterion(own, thr))
    out = [dict(vars=list(k), aic=round(c.aic, 3),
                delta=round(criterion(c, thr) - ref, 2))
           for k, c in seen.items()
           if k != m.vars() and criterion(c, thr) - ref < within]
    return sorted(out, key=lambda a: a["delta"])


def _select(sc, start_spec, start_K, V, thr, lg):
    """select()'s search (its arguments; lg: its timed log)"""
    t0 = time.time()
    cache = {}
    corr = sc.net._predictors[V].corr(method="spearman")
    thr0 = min(THR0, thr)
    ends, paths = {}, {}
    starts = []
    allowed = codes(sc)
    if start_spec and any(int(x[1]) not in allowed
                          for x in start_spec.values()):
        # a start outside the transformations searched: started with the
        # first allowed one, and re-chosen by the transform search below
        start_spec = {v: (x if int(x[1]) in allowed else
                          (x[0], allowed[0], 1.5))
                      for v, x in start_spec.items()}
    if start_spec:
        lg(f"start: TPE search's best {sorted(start_spec)} K {start_K:.1f}")
        mA = tsearch(sc, polish(sc, start_spec, start_K), lg)
        lg(f"  refitted AIC {mA.aic:.2f}")
        starts.append(("tpe_best", mA))
    m0 = polish(sc, {}, 1.0)
    lg(f"start: distance alone, AIC {m0.aic:.2f}")
    starts.append(("distance", m0))
    lg(f"== threshold {thr0:g}")
    for name, m in starts:
        ends[name], paths[name] = search(sc, m, V, thr0, lg, cache, corr,
                                         thr_final=thr)
        lg(f"end ({name}): {list(ends[name].vars()) or 'distance'} AIC "
           f"{ends[name].aic:.2f} criterion "
           f"{criterion(ends[name], thr0):.2f}")
    order = sorted(ends, key=lambda x: criterion(ends[x], thr0))
    later = [x for x in LADDER if thr0 < x < thr] + (
        [thr] if thr > thr0 else [])
    # each first-stage end (with different variables) re-thresholded; the
    # end with the lower criterion at thr0 need not be the better at thr
    finals = {}
    for name in order:
        if any(ends[name].vars() == ends[x].vars() for x in finals):
            continue
        m = ends[name]
        st = {f"{thr0:g}": m.dump()}
        for t in later:
            lg(f"== threshold {t:g}, from the {name} end")
            m, p = rethreshold(sc, m, V, t, lg, corr)
            paths[f"threshold_{t:g}_{name}"] = p
            st[f"{t:g}"] = m.dump()
            lg(f"threshold {t:g} ({name}): {list(m.vars()) or 'distance'} "
               f"AIC {m.aic:.2f} criterion {criterion(m, t):.2f}")
        finals[name] = (m, st)
    k = min(finals, key=lambda x: criterion(finals[x][0], thr))
    m, stages = finals[k]
    if len(finals) > 1:
        lg(f"kept the {k} end's selection")
    # the final model's fit (variance parameters) and each variable's cost
    m = Model(m.spec, m.K, sc.aic(m.spec, m.K, full=True))
    vp = sc.variance_parameters()
    drops = {}
    for v in sorted(m.spec):
        key = tuple(sorted(u for u in m.spec if u != v))
        d = cache.get(key) or polish(
            sc, {u: x for u, x in m.spec.items() if u != v}, m.K)
        drops[v] = round(d.aic - m.aic, 2)
    lg(f"selected: {list(m.vars()) or 'distance alone'} AIC {m.aic:.2f}; "
       f"AIC cost of dropping each: {drops}")
    return dict(model=m, from_start=k, drop_costs=drops, thr=thr,
                variance=vp, ends={x: ends[x].dump() for x in ends},
                finals={x: finals[x][0].dump() for x in finals},
                stages=stages, paths=paths, evaluations=sc.nev,
                seconds=round(time.time() - t0))


def _ricker_swap(sc, m, v):
    """m with v's transformation replaced by the best Ricker-family one
    (v's weight and shape screened from three starting shapes, then
    everything refitted)"""
    best = None
    for t in RICKER:
        for s0 in (1.5, 3.0, 6.0):
            sp = dict(m.spec)
            sp[v] = (m.spec[v][0], t, s0)
            c = polish(sc, sp, m.K, free=[v], maxfev=400)
            if best is None or c.aic < best.aic:
                best = c
    return polish(sc, best.spec, best.K)


def hump_check(sc, m, variables=None, log=_quiet):
    """
    After a selection without the Ricker family: each candidate's AIC gain
    with a humped (Ricker-family) transformation, added to the selected
    model m if not in it ("add"), or in place of its own transformation if
    it is ("swap"; weights, shapes and K refitted). Nothing in the
    selection changes. A gain of at least the selection's threshold means
    that, with the Ricker family searched (--transforms all), the variable
    would enter (or keep a humped form).

    Args:
        sc: a network_likelihood scorer.
        m (Model): the selected model (full score).
        variables (list, optional): candidates (default all of the
            network's).
        log (callable): progress messages.

    Returns:
        dict: {variable: {"gain", "kind", "spec"}}, largest gain first.
    """
    V = list(variables) if variables is not None else list(sc.cols)
    saved = getattr(sc, "transforms", None)
    out = {}
    try:
        sc.transforms = RICKER
        for v in V:
            if v in m.spec:
                c, kind = _ricker_swap(sc, m, v), "swap"
            else:
                c, kind = add_var(sc, m, v), "add"
            w, t, s = c.spec[v]
            out[v] = dict(gain=round(m.aic - c.aic, 2), kind=kind,
                          spec=[round(w, 4), int(t), round(s, 3)])
            log(f"hump check: {v} ({kind}, transform {int(t)}, shape "
                f"{s:.2f}): AIC {c.aic - m.aic:+.2f}")
    finally:
        sc.transforms = saved
    return dict(sorted(out.items(), key=lambda kv: -kv[1]["gain"]))


def rerun_with_humps(sc, res, hc, thr=6.0, log=print):
    """
    After a hump check whose largest gain is at least thr: the selection
    rerun with the Ricker family added to the transformations searched,
    from the selected model with that variable's humped form (added, or in
    place of its own) and from distance alone (select()). The rerun's
    selection is kept if its criterion (AIC + thr per variable) is lower
    than the first selection's (by EPS, as a move); sc.transforms is left
    at the set of the selection kept.

    Args:
        sc: a network_likelihood scorer (its transforms: the first
            selection's).
        res (dict): the first selection (select()).
        hc (dict): its hump check (hump_check(), largest gain first).
        thr (float): AIC threshold per variable of the selection.
        log (callable): progress messages.

    Returns:
        tuple: (the selection kept, a summary for selection.json:
                "start", "transforms", "first", "rerun", "kept")
    """
    m = res["model"]
    v, x = next(iter(hc.items()))
    spec = dict(m.spec)
    spec[v] = tuple(x["spec"])
    first = tuple(codes(sc))
    both = tuple(sorted(set(first) | set(RICKER)))
    sc.transforms = both
    res2 = select(sc, spec, m.K, thr=thr, log=log)

    def crit(r):
        return r["model"].aic + thr * len(r["model"].spec)

    def short(r):
        return dict(selected=list(r["model"].vars()),
                    aic=round(r["model"].aic, 3),
                    criterion=round(crit(r), 3),
                    drop_costs=r["drop_costs"], model=r["model"].dump(),
                    from_start=r["from_start"], seconds=r.get("seconds"))
    keep = crit(res2) < crit(res) - EPS
    if not keep:
        sc.transforms = first
    summary = dict(start=dict(variable=v, kind=x["kind"],
                              spec=list(x["spec"])),
                   transforms=list(both), first=short(res),
                   rerun=short(res2), kept="rerun" if keep else "first")
    return (res2 if keep else res), summary


def write_selection(res, info, prefix, net, sc):
    """
    <prefix>.selection.json (everything), <prefix>.selected.tsv (the
    selected model: one row per variable),
    <prefix>.selected.edgeResistance.tsv (each reach's resistance under the
    selected model, over its length and per km) and
    <prefix>.selected.modelSpec.json (the selected model in modelSpec.json's
    format, for resistnet.predict and the report).
    """
    import pandas as pd
    m = res["model"]
    out = dict(info, selected=list(m.vars()), aic=round(m.aic, 3),
               thr=res["thr"], from_start=res["from_start"],
               drop_costs=res["drop_costs"], variance=res["variance"],
               model=m.dump(), ends=res["ends"], stages=res["stages"],
               paths=res["paths"],
               evaluations=res["evaluations"], seconds=res["seconds"])
    if "alternatives" in res:
        out["alternatives"] = res["alternatives"]
        out["alternatives_within"] = ALT
    if "hump_check" in res:
        out["hump_check"] = res["hump_check"]
    if "hump_rerun" in res:
        out["hump_rerun"] = res["hump_rerun"]
    with open(f"{prefix}.selection.json", "w") as fh:
        json.dump(out, fh, indent=1)
    rows = [dict(variable=v, weight=x[0], transform=int(x[1]), shape=x[2],
                 drop_cost=res["drop_costs"][v])
            for v, x in sorted(m.spec.items())]
    tab = pd.DataFrame(rows, columns=["variable", "weight", "transform",
                                      "shape", "drop_cost"])
    tab["max_resistance"] = m.K
    tab["aic"] = m.aic
    tab["likelihood"] = info.get("likelihood")
    tab.to_csv(f"{prefix}.selected.tsv", sep="\t", index=False)
    e = np.asarray(sc.resistances(m.spec, m.K), float)
    pd.DataFrame({net.reachid_col: list(net._predictors.index),
                  "resistance": e,
                  "resistance_per_km": e / sc.lengths}).to_csv(
        f"{prefix}.selected.edgeResistance.tsv", sep="\t", index=False)
    spec = net.model_spec(sc.ind(m.spec, m.K))
    spec.update(rank=1, aic=float(m.aic), likelihood=info.get("likelihood"))
    with open(f"{prefix}.selected.modelSpec.json", "w") as fh:
        json.dump({"format": "resistnet model specification", "version": 1,
                   "reachid_col": net.reachid_col,
                   "length_col": net.length_col, "models": [spec]},
                  fh, indent=1)


def start_model(hof_file, cols):
    """The best model of a Hall of Fame table: ({variable: (w, t, s)}, K)"""
    import pandas as pd
    r0 = pd.read_csv(hof_file, sep="\t").iloc[0]
    spec = {v: (float(r0[f"{v}_weight"]), int(float(r0[f"{v}_trans"])),
                float(r0[f"{v}_shape"]))
            for v in cols if v in r0.index and str(r0[v]) in ("1", "1.0")}
    try:
        K = float(r0["max_resistance"])
    except (KeyError, TypeError, ValueError):
        K = 100.0
    return spec, K


def run_selection(net, prefix, likelihood="locus", thr=6.0,
                  components=None, verbose=True, transforms=None,
                  hump_rerun=True):
    """
    Stepwise selection after a TPE search of the resistance model: from
    the search's best model (<prefix>.HallOfFame.tsv) and from distance
    alone, under the chosen network likelihood; writes
    <prefix>.selection.json / .selection.log, <prefix>.selected.tsv,
    <prefix>.selected.edgeResistance.tsv and
    <prefix>.selected.modelSpec.json (write_selection()). transforms: the
    transformation codes searched (None: all, 0-8; the CLI passes
    --transforms, whose default is monotone, params.MONOTONE). Without
    the Ricker family, a hump check follows (hump_check()) and, where a
    humped form gains at least thr and hump_rerun is on (the default; the
    CLI's --no_hump_rerun turns it off), the selection is rerun with the
    Ricker family added (rerun_with_humps()).

    Returns:
        dict: select()'s result, or None if selection does not apply.
    """
    from resistnet.network_likelihood import make_scorer
    if getattr(net, "fixWeight", False) or getattr(net, "fixShape", False):
        print("Stepwise selection fits weights and shapes, so it is not run "
              "with --fixWeight or --fixShape.", flush=True)
        return None
    logf = open(f"{prefix}.selection.log", "w")

    def log(s):
        logf.write(s + "\n")
        logf.flush()
        if verbose:
            print(s, flush=True)
    try:
        sc, info = make_scorer(net, likelihood, components=components,
                               verbose=verbose)
        sc.transforms = tuple(transforms) if transforms else None
        info["transforms"] = list(codes(sc))
        log(f"Stepwise selection, likelihood {likelihood}, threshold "
            f"{thr:g} AIC per variable")
        if transforms:
            log(f"Transformations searched: {', '.join(map(str, codes(sc)))}")
        spec0, K0 = start_model(f"{prefix}.HallOfFame.tsv", sc.cols)
        res = select(sc, spec0, K0, thr=thr, log=log)
        if not set(codes(sc)) & set(RICKER):
            log("== hump check (Ricker-family transformations, not "
                "searched above)")
            hc = hump_check(sc, res["model"], log=log)
            big = {v: x for v, x in hc.items() if x["gain"] >= thr}
            if big:
                how = {"add": "added", "swap": "as its transformation"}
                desc = ", ".join(
                    f"{v} ({how[x['kind']]}: AIC -{x['gain']:.1f})"
                    for v, x in big.items())
                note = (f"Note: with a humped (Ricker-family) "
                        f"transformation, {desc} would improve the selected "
                        f"model by at least the threshold ({thr:g}). The "
                        "transformations searched cannot express an effect "
                        "strongest (or weakest) at intermediate values")
            if big and hump_rerun:
                log(note + "; the selection is rerun with the Ricker family "
                    "added.")
                v0 = next(iter(big))
                log(f"== hump rerun (Ricker-family transformations added): "
                    f"from the selected model with {v0}'s humped form, and "
                    "from distance alone")
                first = res["model"]
                res, hr = rerun_with_humps(sc, res, hc, thr=thr, log=log)
                res["hump_rerun"] = hr
                info["transforms"] = list(codes(sc))
                r2 = hr["rerun"]
                if hr["kept"] == "rerun":
                    log(f"Hump rerun kept: "
                        f"{' + '.join(r2['selected']) or 'distance alone'} "
                        f"(criterion {r2['criterion']:.2f}, against "
                        f"{hr['first']['criterion']:.2f} for the first "
                        f"selection, "
                        f"{' + '.join(first.vars()) or 'distance alone'}).")
                else:
                    log(f"Hump rerun not kept: its selection "
                        f"({' + '.join(r2['selected']) or 'distance alone'}"
                        f", criterion {r2['criterion']:.2f}) is not lower "
                        f"than the first's "
                        f"({hr['first']['criterion']:.2f}).")
            elif big:
                log(note + "; if one is plausible, rerun with --transforms "
                    "all.")
            res["hump_check"] = hc
        write_selection(res, info, prefix, net, sc)
    finally:
        logf.close()
    return res
