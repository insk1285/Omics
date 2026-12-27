"""IPA-style upstream regulator analysis on CollecTRI signed TF -> target edges.

For each transcription factor (TF) with known targets among the tested genes:

* overlap p: one-sided hypergeometric test that the TF's targets are enriched among the DEGs
  (universe = tested genes), Benjamini-Hochberg over TFs;
* activation z: z = sum_i(sign(edge_i) * sign(log2FC_i)) / sqrt(N) over the N DEG targets
  (the IPA definition: positive when the observed changes are what activation would predict);
* bias-corrected z: when most DEGs go one way and most edges are activating, z drifts positive for
  every TF. With p_up = fraction of DEGs that are up, each DEG target has expected sign
  mu_i = w_i * (2 p_up - 1); z_bc = sum(x_i - mu_i) / sqrt(sum(1 - mu_i^2)) (as in IPA's bias term);
* predicted state from z: Activated for z >= 2, Inhibited for z <= -2 (needs >= 4 DEG targets, as
  in IPA). As IPA does, the bias is flagged rather than silently removed: "bias_flag" marks a
  state whose bias-corrected z no longer reaches |2| (the call may reflect the overall imbalance);
* degree-preserving network null (degree_null): the DEG labels and signs are moved between genes
  that are regulated by a similar number of TFs, 5000 times. This keeps "DEGs tend to be genes
  that many TFs regulate" and the up/down imbalance, and asks whether THIS TF's targets are more
  often DEG (overlap) and more consistently signed (z) than that. Without it, a TF with many
  popular targets is predicted in almost any strong response (null calibration, 2026-12-26);
* sample-permutation check: the same signed footprint score (perm_test.py) on VST expression with
  sample labels permuted, which keeps gene-gene correlation. A regulator is "called" only when
  overlap q < 0.05, |z| >= 2 and, where the permutation test is informative, its q < 0.05 with the
  same sign.

The edge list is the CollecTRI collection served by OmniPath. OmniPath returns rows in varying
order with varying per-row reference lists, so the file is pinned by a hash of the signed edges
that this module uses, not of the raw bytes.
"""
import csv
import hashlib
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse, stats

COLLECTRI_FILE = "collectri_omnipath.tsv"
COLLECTRI_EDGES_SHA = "17e737177c20925f3879c2215f25d930670be5d0ebf650503dd4aab4e0a7aeb4"
COLLECTRI_EDGES_N = 62579
Z_CUT = 2.0
MIN_Z_TARGETS = 4


def _edge_rows(path):
    with open(path, newline="") as f:
        r = csv.DictReader(f, delimiter="\t")
        return sorted({(d["source_genesymbol"], d["target_genesymbol"], d["consensus_stimulation"], d["consensus_inhibition"])
                       for d in r})


def edges_digest(rows):
    return hashlib.sha256("\n".join("\t".join(x) for x in rows).encode()).hexdigest()


def load_collectri(refs, approved):
    """Signed TF -> target edges (weight +1 activation, -1 repression), checked against the pin."""
    rows = _edge_rows(Path(refs) / COLLECTRI_FILE)
    dig = edges_digest(rows)
    if dig != COLLECTRI_EDGES_SHA:
        raise RuntimeError(f"CollecTRI edge content changed: {dig} ({len(rows)} edges), pinned {COLLECTRI_EDGES_SHA}")
    net = pd.DataFrame(rows, columns=["source", "target", "stim", "inh"])
    net = net[net["source"].isin(approved) & net["target"].isin(approved)]
    net["weight"] = np.where((net["inh"] == "1") & (net["stim"] != "1"), -1.0, 1.0)
    return net.drop_duplicates(["source", "target"])[["source", "target", "weight"]].reset_index(drop=True)


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    if n == 0:
        return p
    o = np.argsort(p)
    q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(q, 1.0)
    return out


def upstream(symt, net, padj=0.05, lfc=1.0, min_targets=3):
    """symt: DE table with gene_id (symbol), log2FoldChange, padj. Returns one row per TF."""
    t = symt.dropna(subset=["log2fc"]).drop_duplicates("gene_id").set_index("gene_id")
    universe = set(t.index)
    is_deg = (t["padj"] < padj) & (t["log2fc"].abs() >= lfc)
    deg = set(t.index[is_deg.fillna(False)])
    M, N = len(universe), len(deg)
    p_up = float((t.loc[sorted(deg), "log2fc"] > 0).mean()) if deg else 0.5
    rows = []
    for tf, g in net[net["target"].isin(universe)].groupby("source"):
        hits = g[g["target"].isin(deg)]
        k = len(hits)
        if k < min_targets:
            continue
        p = stats.hypergeom.sf(k - 1, M, len(g), N)
        pred = hits["weight"].to_numpy() * np.sign(t.loc[hits["target"], "log2fc"].to_numpy())
        z = pred.sum() / math.sqrt(k)
        mu = hits["weight"].to_numpy() * (2 * p_up - 1)
        den = math.sqrt(max(float((1 - mu ** 2).sum()), 1e-9))
        zbc = float((pred - mu).sum() / den)
        state = ""
        if k >= MIN_Z_TARGETS and z >= Z_CUT:
            state = "Activated"
        elif k >= MIN_Z_TARGETS and z <= -Z_CUT:
            state = "Inhibited"
        rows.append(dict(regulator=tf, targets_tested=len(g), deg_targets=k, overlap_p=p, activation_z=z, z_bias_corrected=zbc,
                         consistent=int((pred > 0).sum()), state=state, bias_flag=bool(state) and abs(zbc) < Z_CUT,
                         regulator_log2fc=t["log2fc"].get(tf, np.nan), regulator_padj=t["padj"].get(tf, np.nan),
                         targets_up=",".join(sorted(x for x in hits["target"] if t.loc[x, "log2fc"] > 0)),
                         targets_down=",".join(sorted(x for x in hits["target"] if t.loc[x, "log2fc"] < 0))))
    res = pd.DataFrame(rows, columns=["regulator", "targets_tested", "deg_targets", "overlap_p", "activation_z", "z_bias_corrected", "consistent",
                                      "state", "bias_flag", "regulator_log2fc", "regulator_padj", "targets_up", "targets_down"])
    res["overlap_q"] = bh(res["overlap_p"].to_numpy())
    res["deg_fraction_up"] = p_up
    return res.sort_values(["overlap_p", "activation_z"], key=lambda s: s if s.name == "overlap_p" else -s.abs()).reset_index(drop=True)


def degree_bins(net, genes, bins=10):
    """Untargeted genes form one bin; targeted genes are split into in-degree quantile bins."""
    deg = net[net["target"].isin(set(genes))].groupby("target").size().reindex(genes, fill_value=0)
    b = pd.Series(-1, index=genes)
    t = deg[deg > 0]
    if len(t):
        b[t.index] = pd.qcut(t.rank(method="first"), q=min(bins, len(t)), labels=False)
    return b.to_numpy()


def degree_null(res, symt, net, n=5000, seed=2026, padj=0.05, lfc=1.0, bins=10):
    """Empirical p-values of overlap and activation z against degree-preserving relabelings."""
    t = symt.dropna(subset=["log2fc"]).drop_duplicates("gene_id").set_index("gene_id")
    genes = sorted(t.index)
    gi = {g: i for i, g in enumerate(genes)}
    is_deg = ((t.loc[genes, "padj"] < padj) & (t.loc[genes, "log2fc"].abs() >= lfc)).fillna(False).to_numpy(float)
    sgn = is_deg * np.sign(t.loc[genes, "log2fc"].to_numpy())
    tfs = list(res["regulator"])
    ti = {r: i for i, r in enumerate(tfs)}
    e = net[net["source"].isin(ti) & net["target"].isin(gi)]
    W = sparse.csr_matrix((e["weight"].to_numpy(float), (e["source"].map(ti), e["target"].map(gi))), shape=(len(tfs), len(genes)))
    A = abs(W)
    k0, s0 = A @ is_deg, W @ sgn
    z0 = s0 / np.sqrt(np.maximum(k0, 1))
    groups = [np.flatnonzero(degree_bins(net, genes, bins) == b) for b in np.unique(degree_bins(net, genes, bins))]
    rng = np.random.default_rng(seed)
    ge_k = np.zeros(len(tfs))
    ge_z = np.zeros(len(tfs))
    perm = np.arange(len(genes))
    for _ in range(n):
        for g in groups:
            perm[g] = rng.permutation(g)
        d, sg = is_deg[perm], sgn[perm]
        k, sc = A @ d, W @ sg
        z = sc / np.sqrt(np.maximum(k, 1))
        ge_k += k >= k0 - 1e-9
        ge_z += np.sign(z0) * z >= np.abs(z0) - 1e-9
    out = res.copy()
    out["degnull_overlap_p"] = (1 + ge_k) / (1 + n)
    out["degnull_z_p"] = np.where(z0 != 0, (1 + ge_z) / (1 + n), 1.0)
    out["degnull_overlap_q"] = bh(out["degnull_overlap_p"].to_numpy())
    out["degnull_z_q"] = bh(out["degnull_z_p"].to_numpy())
    return out


def add_permutation(res, perm, informative):
    """Merge the sample-permutation footprint test; set 'called' and a plain-language 'evidence'."""
    p = perm.set_index("source")[["score", "perm_p", "perm_padj"]].rename(columns={"score": "perm_score"})
    res = res.join(p, on="regulator")
    predicted = (res["overlap_q"] < 0.05) & (res["state"] != "")
    specific = predicted.copy()
    if "degnull_z_q" in res:   # specific beyond target popularity and the up/down imbalance
        specific = predicted & (res["degnull_overlap_q"] < 0.05) & (res["degnull_z_q"] < 0.05)
    same = np.sign(res["perm_score"]) == np.sign(res["activation_z"])
    sample_ok = (res["perm_padj"] < 0.05) & same
    res["called"] = specific & sample_ok if informative else False
    res["evidence"] = np.select(
        [res["called"], specific & (not informative), specific, predicted],
        ["called", "network-specific; too few samples to confirm", "network-specific; sample test does not confirm",
         "not specific (fits any regulator with popular targets)"], "")
    return res
