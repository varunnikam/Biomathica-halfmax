# Copyright 2026 Biomathica. Licensed under the Apache License, Version 2.0.
"""Makes test/reference.json with SciPy and statsmodels, which the JavaScript is compared against.
Run: pip install scipy statsmodels && python test/make_reference.py"""
import json, pathlib
import numpy as np
from scipy import stats, optimize
from statsmodels.stats.multicomp import pairwise_tukeyhsd
import statsmodels.api as sm

rng = np.random.default_rng(20261222)
R = {}
R["t"] = [[t, df, 2 * stats.t.sf(t, df)] for t in (0.01, 0.5, 2.1, 8, 40) for df in (1, 2, 3.7, 10, 120, 5000)]
R["tcrit"] = [[a, df, stats.t.isf(a / 2, df)] for a in (0.05, 0.01) for df in (1, 2, 4.4, 10, 300)]
R["f"] = [[F, a, b, stats.f.sf(F, a, b)] for F in (0.2, 1, 4.5, 60) for a in (1, 2, 7) for b in (3, 12, 200)]
R["norm"] = [[z, stats.norm.sf(z)] for z in (-3, -0.4, 0, 0.7, 2, 5, 9)]
R["tukey"] = [[q, k, df, stats.studentized_range.sf(q, k, df)] for q in (0.5, 2, 3.5, 5, 9) for k in (2, 3, 6, 10) for df in (2, 4, 12, 60, 400)]

def r(a, d=3): return [round(float(v), d) for v in a]
groups = []
for i in range(12):
    na, nb = rng.integers(3, 14, 2)
    a, b = r(rng.normal(10, 2, na)), r(rng.normal(11 + i % 3, 1 + i % 4, nb))
    if i % 3 == 2: a, b = r(a, 0), r(b, 0)  # ties
    m = min(na, nb)
    w, s, p = stats.ttest_ind(a, b, equal_var=False), stats.ttest_ind(a, b), stats.ttest_rel(a[:m], b[:m])
    o = stats.ttest_1samp(a, 9.5)
    ties = len(set(a + b)) < len(a + b)
    u = stats.mannwhitneyu(a, b, method="asymptotic" if ties else "exact")
    ci = lambda t: list(t.confidence_interval(0.95))
    groups.append(dict(a=a, b=b, m=int(m), welch=[w.statistic, w.df, w.pvalue, *ci(w)], student=[s.statistic, s.df, s.pvalue, *ci(s)],
        paired=[p.statistic, p.df, p.pvalue, *ci(p)], one=[o.statistic, o.df, o.pvalue], mw=[u.statistic, u.pvalue]))
R["groups"] = groups
an = []
for i in range(6):
    g = [r(rng.normal(5 + (j * i) / 4, 1.2, int(rng.integers(3, 9)))) for j in range(3 + i % 3)]
    f = stats.f_oneway(*g)
    lab = np.concatenate([[f"g{j}"] * len(v) for j, v in enumerate(g)])
    th = pairwise_tukeyhsd(np.concatenate(g), lab)
    sp = stats.tukey_hsd(*g); c = sp.confidence_interval(0.95)
    an.append(dict(g=g, F=f.statistic, p=f.pvalue, pairs=[[a, b, sp.statistic[a, b], sp.pvalue[a, b], c.low[a, b], c.high[a, b]] for a in range(len(g)) for b in range(a + 1, len(g))]))
    assert np.allclose(th.meandiffs, [-q[2] for q in an[-1]["pairs"]])
R["anova"] = an

def curve(f, x, y, p0, w=None):
    s = None if w is None else 1 / np.sqrt(w)
    p, c = optimize.curve_fit(f, x, y, p0=p0, sigma=s, absolute_sigma=False, maxfev=100000, xtol=1e-14, ftol=1e-14, gtol=1e-14)
    return dict(params=list(p), se=list(np.sqrt(np.diag(c))))
def l4(x, b, t, c, h):
    with np.errstate(divide="ignore"):
        lx = np.log10(x)
    return np.where(x == 0, b if h > 0 else t, b + (t - b) / (1 + 10.0 ** ((c - np.where(x == 0, 0, lx)) * h)))
L = []
for i in range(14):
    dose = np.repeat([0, .001, .003, .01, .03, .1, .3, 1, 3, 10] if i % 2 else [.01, .03, .1, .3, 1, 3, 10, 30], 1 + i % 3)
    b, t, c, h = rng.uniform(0, 12), rng.uniform(85, 110), rng.uniform(-1.2, .3), rng.choice([-1, 1]) * rng.uniform(.7, 2.2)
    y = np.array(r(l4(dose, b, t, c, h) + rng.normal(0, 3, len(dose))))
    w = None if i % 4 else 1 / np.abs(np.maximum(y, 1)) 
    L.append(dict(x=list(map(float, dose)), y=list(y), w=None if w is None else list(w), **curve(l4, dose, y, [b, t, c, h], w)))
R["logistic"] = L
K = []
S = np.repeat([.5, 1, 2, 5, 10, 20, 50, 100], 2).astype(float)
mods = dict(mm=(lambda s, V, K: V * s / (K + s), [100, 8]), hill=(lambda s, V, K, n: V * s**n / (K**n + s**n), [100, 9, 1.8]),
            inhib=(lambda s, V, K, Ki: V * s / (K + s * (1 + s / Ki)), [120, 6, 60]))
for name, (f, p) in mods.items():
    for _ in range(4):
        y = np.array(r(f(S, *p) + rng.normal(0, 2, len(S))))
        K.append(dict(model=name, x=list(S), y=list(y), **curve(f, S, y, p)))
R["kinetics"] = K
P = []
X = np.repeat([0, 125, 250, 500, 750, 1000, 1500, 2000], 3).astype(float)
for i in range(6):
    y = np.array(r(.05 + 9e-4 * X - 5e-8 * X**2 + rng.normal(0, .012, len(X)), 4))
    w = None if i % 2 else 1 / (X + 10)
    for kind, D in dict(line=np.c_[np.ones_like(X), X], origin=X[:, None], quad=np.c_[np.ones_like(X), X, X**2]).items():
        m = sm.WLS(y, D, weights=np.ones_like(X) if w is None else w).fit()
        P.append(dict(kind=kind, x=list(X), y=list(y), w=None if w is None else list(w), params=list(m.params), se=list(m.bse), ssr=m.ssr,
                      r2=None if kind == "origin" else m.rsquared))
R["linear"] = P
pathlib.Path(__file__).with_name("reference.json").write_text(json.dumps(R, default=float))
