"""Sample-label permutation tests for gene-set and regulator scores.

Gene-level ranking tests (gseapy gene-set permutation, ULM t) treat genes as independent and are
anti-conservative when genes are correlated. Here the null is built by permuting SAMPLE labels,
which keeps the gene-gene correlation intact (as in phenotype-permutation GSEA):

1. Per-gene statistic: OLS t of the group coefficient on log2 normalized expression with the
   declared covariates (vectorized over genes).
2. Set score: weighted mean of gene t over set members (weights +1 for gene sets, CollecTRI
   +/-1, PROGENy weights).
3. Null: group labels permuted within covariate strata (unpaired) or swapped within pairs
   (paired, sign flip). Exact enumeration when the number of distinct relabelings <= max_exact,
   otherwise seeded Monte Carlo. p = (1 + #{|null| >= |obs|}) / (1 + B).

The smallest attainable p is 1/(1+B); with 3 vs 3 samples there are only 20 relabelings,
so p >= 0.05 and nothing can be significant after correction. This is reported, not hidden.
"""
import itertools
import math

import numpy as np
import pandas as pd
from scipy import sparse, stats


def ols_t(Y, X, col):
    """t statistic of column `col` of design X for every row of Y (genes x samples)."""
    XtX_inv = np.linalg.pinv(X.T @ X)
    B = Y @ X @ XtX_inv.T
    resid = Y - B @ X.T
    dof = X.shape[0] - np.linalg.matrix_rank(X)
    s2 = (resid ** 2).sum(axis=1) / max(dof, 1)
    se = np.sqrt(s2 * XtX_inv[col, col])
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.where(se > 0, B[:, col] / se, 0.0)
    return t


def design(group, covars):
    """Intercept + covariate dummies + group indicator (last column)."""
    parts = [np.ones((len(group), 1))]
    for c in covars.columns:
        d = pd.get_dummies(covars[c].astype(str), drop_first=True, dtype=float).to_numpy()
        if d.size:
            parts.append(d)
    parts.append(np.asarray(group, float)[:, None])
    return np.hstack(parts)


def relabelings(group, strata=None, pairs=None, max_exact=5000, n_mc=1000, seed=11):
    """Yield permuted 0/1 group vectors (the observed labeling is included in exact mode)."""
    group = np.asarray(group, int)
    rng = np.random.default_rng(seed)
    if pairs is not None:
        pairs = np.asarray(pairs)
        ids = sorted(set(pairs))
        n = len(ids)
        if 2 ** n <= max_exact:
            for flips in itertools.product([0, 1], repeat=n):
                g = group.copy()
                for pid, f in zip(ids, flips):
                    if f:
                        idx = np.where(pairs == pid)[0]
                        g[idx] = 1 - g[idx]
                yield g
        else:
            for _ in range(n_mc):
                g = group.copy()
                for pid in ids:
                    if rng.random() < 0.5:
                        idx = np.where(pairs == pid)[0]
                        g[idx] = 1 - g[idx]
                yield g
        return
    strata = np.zeros(len(group), int) if strata is None else pd.factorize(np.asarray(strata))[0]
    blocks = [np.where(strata == s)[0] for s in np.unique(strata)]
    total = math.prod(math.comb(len(b), int(group[b].sum())) for b in blocks)
    if total <= max_exact:
        choices = [list(itertools.combinations(b, int(group[b].sum()))) for b in blocks]
        for combo in itertools.product(*choices):
            g = np.zeros(len(group), int)
            for sel in combo:
                g[list(sel)] = 1
            yield g
    else:
        for _ in range(n_mc):
            g = np.zeros(len(group), int)
            for b in blocks:
                g[rng.choice(b, int(group[b].sum()), replace=False)] = 1
            yield g


def n_relabelings(group, strata=None, pairs=None, max_exact=5000, n_mc=1000):
    group = np.asarray(group, int)
    if pairs is not None:
        n = len(set(pairs))
        return (2 ** n, True) if 2 ** n <= max_exact else (n_mc, False)
    strata = np.zeros(len(group), int) if strata is None else pd.factorize(np.asarray(strata))[0]
    total = math.prod(math.comb(int((strata == s).sum()), int(group[strata == s].sum())) for s in np.unique(strata))
    return (total, True) if total <= max_exact else (n_mc, False)


def weight_matrix(genes, net, min_n=5, max_n=None):
    """Sparse sets x genes weight matrix normalized to a weighted mean; keeps sets with min_n..max_n members."""
    gi = {g: i for i, g in enumerate(genes)}
    n = net[net["target"].isin(gi)].drop_duplicates(["source", "target"])
    size = n.groupby("source")["target"].nunique()
    keep = size[(size >= min_n) & ((size <= max_n) if max_n else True)].index
    n = n[n["source"].isin(keep)]
    srcs = sorted(keep)
    si = {s: i for i, s in enumerate(srcs)}
    W = sparse.csr_matrix((n["weight"].to_numpy(float), (n["source"].map(si).to_numpy(), n["target"].map(gi).to_numpy())),
                          shape=(len(srcs), len(genes)))
    norm = np.asarray(abs(W).sum(axis=1)).ravel()
    W = sparse.diags(1 / norm) @ W
    return srcs, W.tocsr(), size[keep]


def sets_to_net(sets):
    return pd.DataFrame([(k, g, 1.0) for k, v in sets.items() for g in v], columns=["source", "target", "weight"])


def permutation_scores(expr, group, nets, covars=None, strata=None, pairs=None, max_exact=5000, n_mc=1000, seed=11,
                       center=(), min_n=5, max_n=None):
    """expr: genes x samples log2 expression (symbols). group: 0/1 (1 = numerator).
    nets: {name: DataFrame(source, target, weight)}. Returns {name: DataFrame}, info.
    Names listed in `center` are scored competitively: mean t in the set minus mean t of all genes,
    so a global shift does not make every set significant (the null still permutes samples)."""
    expr = expr.loc[expr.var(axis=1) > 0]
    Y = expr.to_numpy(float)
    covars = pd.DataFrame(index=expr.columns) if covars is None else covars
    if pairs is not None:
        covars = pd.DataFrame({"pair": np.asarray(pairs)}, index=expr.columns)
    per = lambda x, k: x.get(k) if isinstance(x, dict) else x  # noqa: E731  (min_n / max_n may be per net)
    mats = {k: weight_matrix(list(expr.index), v, per(min_n, k), per(max_n, k)) for k, v in nets.items()}
    sc = lambda k, t: mats[k][1] @ (t - t.mean() if k in center else t)  # noqa: E731
    obs_t = ols_t(Y, design(group, covars), -1)
    obs = {k: sc(k, obs_t) for k in mats}
    null = {k: [] for k in nets}
    B = 0
    for g in relabelings(group, strata=strata, pairs=pairs, max_exact=max_exact, n_mc=n_mc, seed=seed):
        t = ols_t(Y, design(g, covars), -1)
        for k in mats:
            null[k].append(sc(k, t))
        B += 1
    total, exact = n_relabelings(group, strata, pairs, max_exact, n_mc)
    out = {}
    for k, (srcs, W, size) in mats.items():
        N = np.array(null[k])
        o = obs[k]
        if exact:
            p = (np.abs(N) >= np.abs(o) - 1e-12).sum(axis=0) / B   # observed labeling is in the set
        else:
            p = (1 + (np.abs(N) >= np.abs(o) - 1e-12).sum(axis=0)) / (1 + B)
        z = (o - N.mean(axis=0)) / N.std(axis=0).clip(min=1e-12)
        df = pd.DataFrame({"source": srcs, "size": size.loc[srcs].to_numpy(), "score": o, "null_z": z, "perm_p": p})
        df["perm_padj"] = stats.false_discovery_control(df["perm_p"].to_numpy(), method="bh")
        out[k] = df.sort_values("perm_p").reset_index(drop=True)
    info = dict(relabelings=int(B), exact=bool(exact), min_p=float(1 / B if exact else 1 / (1 + B)),
                genes=int(len(expr)))
    return out, info
