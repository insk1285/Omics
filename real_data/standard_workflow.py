"""Standard workflow for the expression-table tier: Normalization -> DEG -> GO -> GSEA.

    python -B real_data/standard_workflow.py --counts counts.tsv --samples samples.tsv \
        --project project.json --refs <reference folder> --output <new folder>

Same inputs and validation as customer_run.py (the Advanced tier adds TF, pathway activity and
cell populations on top of this). Steps:

1. Normalization: DESeq2 median-of-ratios size factors, normalized counts, VST
   (pydeseq2, blind to design). QC figures: library size and detected genes, distributions before
   and after normalization, sample-to-sample distance heatmap, PCA.
2. DEG per contrast: PyDESeq2 Wald test (unshrunk log2FC, BH). Volcano, MA plot, top-gene heatmap.
3. GO over-representation: engine.ora (exact hypergeometric, BH over all/up/down) on MSigDB C5
   GO BP, CC and MF (terms with 10-500 tested genes), DEGs = padj < 0.05 and |log2FC| >= 1.
4. GSEA: gseapy preranked GSEA on the Wald statistic (Hallmark, GO BP; gene-set permutation),
   plus a sample-label permutation test (perm_test.py) that keeps gene-gene correlation.
   A set is called only when both agree (GSEA FDR < 0.05 and permutation q < 0.05, same sign).
5. Upstream regulators (IPA-style, upstream.py): CollecTRI TF -> target overlap p and activation
   z-score, checked by the sample-permutation footprint test. Network figure of the top regulators.
6. Literature tagging (literature.py): PubTator3 article counts for the top DEGs and predicted
   regulators, alone and with the project's "literature_context" terms, relation types, top
   diseases and key PMIDs. Skipped with --no-literature.
"""
import argparse
import base64
import html
import json
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from adjustText import adjust_text  # noqa: E402
from scipy.cluster import hierarchy  # noqa: E402
from scipy.spatial.distance import pdist, squareform  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import de, idmap, literature, mechanism, perm_test, upstream  # noqa: E402
from customer_run import InputError, read_table, validate  # noqa: E402

GO_FILES = {"BP": "c5.go.bp.v2026.2.Hs.symbols.gmt", "CC": "c5.go.cc.v2026.2.Hs.symbols.gmt",
            "MF": "c5.go.mf.v2026.2.Hs.symbols.gmt"}
UP, DOWN, GREY = "#C44E52", "#4C72B0", "#C8C8C8"
LIMITS = [
    "Research use only. No clinical, diagnostic or causal claims.",
    "GO and Hallmark results describe which annotated gene groups change together; they do not show mechanism or causation.",
    "Preranked GSEA permutes genes and ignores inter-gene correlation, so its FDR alone is optimistic. "
    "Sets are called only when the sample-label permutation test agrees.",
    "With few samples per group the permutation test has a floor on its p-value (reported per contrast); "
    "below about 4 vs 4 it cannot reach significance after correction.",
    "log2 fold changes are unshrunk Wald estimates; low-count genes can have large but noisy fold changes.",
    "Upstream regulators are hypotheses about regulator activity, not evidence that the regulator itself changed. Only "
    "network-specific regulators (beating degree-preserving network shuffles) are worth following up; curated edge signs "
    "may not hold in this tissue, and TFs sharing most targets (e.g. NF-κB subunits, E2F family) cannot be told apart.",
    "Literature counts are text-mined co-mentions in PubMed (PubTator3, all species). A high count does not mean the link is "
    "established, and a zero count can reflect naming or indexing gaps. Counts change as new papers are indexed.",
]


def load_go(root):
    return {k: mechanism.read_gmt_bytes(mechanism._checked(root, f)) for k, f in GO_FILES.items()}


def short(term, n=48):
    t = re.sub(r"^(GOBP|GOCC|GOMF|HALLMARK)_", "", term).replace("_", " ").lower()
    return t if len(t) <= n else t[: n - 1] + "…"


def fq(q):
    return "<1e-3" if q < 1e-3 else f"{q:.2g}"


def img(p):
    return "data:image/png;base64," + base64.b64encode(p.read_bytes()).decode()


def save(fig, path):
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------- 1. normalization
def normalize(counts, smeta, min_count=10, min_samples=3):
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.default_inference import DefaultInference
    keep = (counts >= min_count).sum(axis=1) >= min(min_samples, counts.shape[1])
    c = counts[keep]
    md = pd.DataFrame({"all": "a"}, index=c.columns)
    dds = DeseqDataSet(counts=c.T, metadata=md, design="~ 1", inference=DefaultInference(n_cpus=4), quiet=True)
    dds.fit_size_factors()
    dds.vst(use_design=False)
    sf = pd.Series(dds.obs["size_factors"].to_numpy(), index=c.columns, name="size_factor")
    normed = pd.DataFrame(dds.layers["normed_counts"].T, index=c.index, columns=c.columns)
    vst = pd.DataFrame(dds.layers["vst_counts"].T, index=c.index, columns=c.columns)
    return dict(filtered=c, size_factors=sf, normed=normed, vst=vst, genes_kept=int(keep.sum()), genes_in=int(len(counts)))


def colors_for(smeta, factor):
    levels = list(pd.unique(smeta[factor].astype(str)))
    cmap = {lvl: plt.cm.tab10(i % 10) for i, lvl in enumerate(levels)}
    return smeta[factor].astype(str).map(cmap), cmap


def fig_normalization(norm, counts, smeta, factor, out):
    col, cmap = colors_for(smeta, factor)
    order = smeta.sort_values(factor).index
    lib = counts[order].sum() / 1e6
    det = (counts[order] > 0).sum()
    fig = plt.figure(figsize=(15, 9))
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.1])
    ax = fig.add_subplot(gs[0, 0])
    ax.bar(range(len(order)), lib, color=col[order], edgecolor="none")
    ax.set_ylabel("Assigned reads (millions)")
    ax.set_xticks([])
    ax.set_xlabel(f"{len(order)} samples, ordered by {factor}")
    ax2 = ax.twinx()
    ax2.plot(range(len(order)), det / 1e3, "k.", ms=3)
    ax2.set_ylabel("Detected genes (thousands, dots)")
    ax.set_title("A  Library size and detected genes", fontsize=10, loc="left")
    ax = fig.add_subplot(gs[0, 1])
    sf = norm["size_factors"][order]
    ax.scatter(lib, sf, c=list(col[order]), s=22, edgecolor="k", linewidth=0.3)
    ax.set_xlabel("Assigned reads (millions)")
    ax.set_ylabel("DESeq2 size factor")
    ax.set_title("B  Size factors track library size", fontsize=10, loc="left")
    ax = fig.add_subplot(gs[0, 2])
    raw = np.log2(norm["filtered"][order] + 1)
    after = norm["vst"][order]
    pos = np.arange(len(order))
    w = 0.38 if len(order) <= 40 else 0.45
    kw = dict(widths=w, showfliers=False, patch_artist=True, medianprops=dict(color="k", lw=0.8),
              whiskerprops=dict(lw=0.5), capprops=dict(lw=0.5))
    b1 = ax.boxplot([raw[s] for s in order], positions=pos - w / 2, **kw)
    b2 = ax.boxplot([after[s] for s in order], positions=pos + w / 2, **kw)
    for b in b1["boxes"]:
        b.set(facecolor="#E5E5E5", lw=0.4)
    for b, s in zip(b2["boxes"], order):
        b.set(facecolor=col[s], lw=0.4)
    ax.set_xticks([])
    ax.set_ylabel("log2 expression")
    ax.set_title("C  Before (grey: log2 raw) and after (VST)", fontsize=10, loc="left")
    # distance heatmap
    ax = fig.add_subplot(gs[1, 0:2])
    v = norm["vst"]
    top = v.loc[v.var(axis=1).sort_values(ascending=False).index[:2000]]
    d = pdist(top.T.to_numpy(), "euclidean")
    link = hierarchy.linkage(d, "average")
    leaves = hierarchy.leaves_list(link)
    D = squareform(d)[np.ix_(leaves, leaves)]
    names = top.columns[leaves]
    im = ax.imshow(D, cmap="viridis_r", aspect="auto", interpolation="nearest")
    ax.set_xticks([])
    if len(names) <= 50:
        ax.set_yticks(range(len(names)), names, fontsize=5.5)
    else:
        ax.set_yticks([])
    for i, s in enumerate(names):
        ax.add_patch(plt.Rectangle((-2.5, i - 0.5), 1.6, 1, color=col[s], clip_on=False))
    ax.set_xlim(-2.6, len(names) - 0.5)
    ax.set_title("D  Sample-to-sample distance (VST, top 2,000 variable genes; average-linkage order)", fontsize=10, loc="left")
    fig.colorbar(im, ax=ax, shrink=0.7, label="Euclidean distance")
    ax = fig.add_subplot(gs[1, 2])
    z = top.sub(top.mean(axis=1), axis=0).T.to_numpy()
    u, s, _ = np.linalg.svd(z, full_matrices=False)
    var = s ** 2 / (s ** 2).sum()
    pc = pd.DataFrame(u[:, :3] * s[:3], index=top.columns, columns=["PC1", "PC2", "PC3"])
    for lvl, c in cmap.items():
        idx = smeta.index[smeta[factor].astype(str) == lvl]
        ax.scatter(pc.loc[idx, "PC1"], pc.loc[idx, "PC2"], s=30, color=c, edgecolor="k", linewidth=0.3, label=lvl)
    ax.set_xlabel(f"PC1 ({var[0] * 100:.0f}%)")
    ax.set_ylabel(f"PC2 ({var[1] * 100:.0f}%)")
    ax.legend(fontsize=7, frameon=False, title=factor, title_fontsize=7)
    ax.set_title("E  PCA (VST, top 2,000 variable genes)", fontsize=10, loc="left")
    fig.tight_layout()
    save(fig, out)
    return pc, var


# ---------------------------------------------------------------- 2. DEG
def fig_deg(symt, vst_c, meta_c, spec, out, n_label=12, n_heat=40):
    sig = (symt["padj"] < 0.05) & (symt["log2fc"].abs() >= 1)
    up, dn = sig & (symt["log2fc"] > 0), sig & (symt["log2fc"] < 0)
    colr = np.where(up, UP, np.where(dn, DOWN, GREY))
    fig = plt.figure(figsize=(16, 5.6))
    gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 1.25])
    ax = fig.add_subplot(gs[0])
    y = -np.log10(symt["pvalue"].clip(lower=1e-300))
    ax.scatter(symt["log2fc"], y, s=3, c=colr, linewidths=0, rasterized=True)
    ax.axvline(-1, c="k", lw=0.4, ls=":")
    ax.axvline(1, c="k", lw=0.4, ls=":")
    lab = symt[sig].assign(y=y[sig], r=y[sig] * symt.loc[sig, "log2fc"].abs())
    lab = pd.concat([lab.nlargest(n_label // 2, "y"), lab.nlargest(n_label, "r")]).drop_duplicates("gene_id").head(n_label)
    texts = [ax.text(r["log2fc"], r["y"], r["gene_id"], fontsize=6.5) for _, r in lab.iterrows()]
    if texts:
        adjust_text(texts, ax=ax, arrowprops=dict(arrowstyle="-", lw=0.3, color="0.4"))
    ax.set_xlabel(f"log2 fold change ({spec['numerator']} / {spec['denominator']})")
    ax.set_ylabel("-log10 p")
    ax.set_title(f"A  Volcano: {int(up.sum())} up, {int(dn.sum())} down (padj<0.05, |log2FC|≥1)", fontsize=10, loc="left")
    ax = fig.add_subplot(gs[1])
    ax.scatter(np.log10(symt["baseMean"] + 1), symt["log2fc"], s=3, c=colr, linewidths=0, rasterized=True)
    ax.axhline(0, c="k", lw=0.5)
    ax.set_xlabel("log10 mean normalized count")
    ax.set_ylabel("log2 fold change")
    ax.set_title("B  MA plot", fontsize=10, loc="left")
    ax = fig.add_subplot(gs[2])
    top = symt[sig].nsmallest(n_heat, "pvalue")
    if len(top) < 2:
        top = symt.nsmallest(n_heat, "pvalue")
        note = " (no DEGs; top genes by p shown)"
    else:
        note = ""
    order = meta_c.sort_values(spec["factor"], key=lambda s: s.map({spec["denominator"]: 0, spec["numerator"]: 1})).index
    M = vst_c.reindex(top["gene_id"])[order].dropna()
    M = M.sub(M.mean(axis=1), axis=0).div(M.std(axis=1).replace(0, np.nan), axis=0).fillna(0)
    if len(M) > 2:
        M = M.iloc[hierarchy.leaves_list(hierarchy.linkage(M.to_numpy(), "average", metric="correlation"))]
    im = ax.imshow(M.to_numpy(), aspect="auto", cmap="RdBu_r", vmin=-2.5, vmax=2.5, interpolation="nearest")
    ax.set_yticks(range(len(M)), M.index, fontsize=5.5)
    ng = int((meta_c[spec["factor"]] == spec["denominator"]).sum())
    ax.axvline(ng - 0.5, c="k", lw=1)
    ax.set_xticks([(ng - 1) / 2, ng + (len(order) - ng - 1) / 2], [spec["denominator"], spec["numerator"]], fontsize=8)
    ax.set_title(f"C  Top {len(M)} DEGs by p, row z-score (VST){note}", fontsize=10, loc="left")
    fig.colorbar(im, ax=ax, shrink=0.6)
    fig.tight_layout()
    save(fig, out)
    return int(up.sum()), int(dn.sum())


# ---------------------------------------------------------------- 3. GO ORA
def go_ora(symt, go, min_size=10, max_size=500):
    universe = set(symt["gene_id"])
    res = []
    for ont, sets in go.items():
        sub = {k: v for k, v in sets.items() if min_size <= len(universe.intersection(v)) <= max_size}
        r = mechanism.engine_ora(symt, sub)
        r.insert(0, "ontology", ont)
        res.append(r)
    r = pd.concat(res, ignore_index=True)
    r["gene_ratio"] = r["overlap"] / r["selected_size"].replace(0, np.nan)
    r["fold_enrichment"] = (r["overlap"] / r["selected_size"].replace(0, np.nan)) / (r["pathway_size"] / r["universe_size"])
    return r.sort_values(["ontology", "direction", "pvalue"]).reset_index(drop=True)


def fig_go(ora, out, n=8):
    fig, axes = plt.subplots(1, 3, figsize=(18, 6.2))
    sm = None
    for ax, ont in zip(axes, ("BP", "CC", "MF")):
        rows = []
        for dirn, sign in (("up", 1), ("down", -1)):
            d = ora[(ora["ontology"] == ont) & (ora["direction"] == dirn) & (ora["padj"] < 0.05) & (ora["overlap"] >= 3)]
            d = d.nsmallest(n, "pvalue").assign(sign=sign)
            rows.append(d)
        d = pd.concat(rows)
        if d.empty:
            ax.text(0.5, 0.5, "No GO term with q < 0.05", ha="center", va="center", transform=ax.transAxes)
            ax.set_axis_off()
            ax.set_title(f"{'ABC'[('BP', 'CC', 'MF').index(ont)]}  GO {ont}", fontsize=10, loc="left")
            continue
        d = d.iloc[::-1]
        ypos = np.arange(len(d)) + (2 * n - len(d))
        q = -np.log10(d["padj"].clip(lower=1e-30))
        sm = ax.scatter(d["fold_enrichment"] * d["sign"], ypos, s=12 + d["overlap"].clip(upper=150) * 1.6, c=q, cmap="magma_r",
                        vmin=1.3, vmax=max(4, float(np.nanpercentile(q, 95))), edgecolor="k", linewidth=0.3)
        ax.axvline(0, c="k", lw=0.5)
        ax.set_yticks(ypos, [f"{short(t)} ({o})" for t, o in zip(d["pathway"], d["overlap"])], fontsize=7)
        ax.set_ylim(-0.7, 2 * n - 0.3)
        ax.set_xlabel("Fold enrichment (left: down-regulated DEGs, right: up-regulated)")
        lim = float(d["fold_enrichment"].max()) * 1.15
        ax.set_xlim(-lim, lim)
        ax.set_title(f"{'ABC'[('BP', 'CC', 'MF').index(ont)]}  GO {ont}: top terms per direction", fontsize=10, loc="left")
        fig.colorbar(sm, ax=ax, shrink=0.5, label="-log10 q")
    fig.tight_layout()
    save(fig, out)


# ---------------------------------------------------------------- 4. GSEA
MIN_RELABELINGS = 200   # below this the permutation p-value floor (>= 0.005) makes BH calls impossible


def combine(gsea, perm, name, informative=True):
    """called = GSEA q<0.05 and permutation q<0.05 in the same direction. When the design has too few
    relabelings for the permutation test to say anything, calls fall back to GSEA q<0.05 and the
    report flags the contrast as 'GSEA only, read as ranking'."""
    p = perm.rename(columns={"source": "pathway", "score": "perm_score"})
    m = gsea.merge(p[["pathway", "perm_score", "null_z", "perm_p", "perm_padj"]], on="pathway", how="left")
    if informative:
        m["called"] = (m["fdr"] < 0.05) & (m["perm_padj"] < 0.05) & (np.sign(m["nes"]) == np.sign(m["perm_score"]))
    else:
        m["called"] = m["fdr"] < 0.05
    m.insert(0, "collection", name)
    return m


def running_es(symt, sets, terms):
    import gseapy
    rnk = symt.set_index("gene_id")["statistic"].sort_values(ascending=False)
    pre = gseapy.prerank(rnk=rnk, gene_sets={t: sets[t] for t in terms}, min_size=5, max_size=5000,
                         permutation_num=0, seed=7, outdir=None, verbose=False)
    return rnk, pre.results


def fig_gsea(symt, hm, bp, hallmark, out, n=12, informative=True):
    fig = plt.figure(figsize=(17, 10))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.25, 1])
    for k, (tab, title) in enumerate(((hm, "A  Hallmark GSEA"), (bp, "B  GO BP GSEA"))):
        ax = fig.add_subplot(gs[0, k if k == 0 else slice(1, 3)])
        d = pd.concat([tab[tab["nes"] > 0].nsmallest(n // 2 if k else n // 2, "pvalue"),
                       tab[tab["nes"] < 0].nsmallest(n // 2, "pvalue")]).sort_values("nes")
        colors = [(UP if v > 0 else DOWN) if c else GREY for v, c in zip(d["nes"], d["called"])]
        ax.barh(range(len(d)), d["nes"], color=colors)
        ax.set_yticks(range(len(d)), [short(t, 60) for t in d["pathway"]], fontsize=7)
        for i, (_, r) in enumerate(d.iterrows()):
            # stats text on the empty side of the zero line, so it never collides with the term labels
            ax.text(-0.08 if r["nes"] > 0 else 0.08, i, f"q={fq(r['fdr'])} | perm p={r['perm_p']:.2g}, q={fq(r['perm_padj'])}",
                    va="center", ha="right" if r["nes"] > 0 else "left", fontsize=5.5, color="0.25")
        ax.axvline(0, c="k", lw=0.5)
        lim = float(d["nes"].abs().max()) * 1.9 if len(d) else 1
        ax.set_xlim(-lim, lim)
        ax.set_xlabel("NES (colored = called by both tests; grey = not called)" if informative else
                      "NES (colored = GSEA q<0.05; too few samples for the permutation check)")
        ax.set_title(title + ": top sets by p per direction", fontsize=10, loc="left")
    # three strongest Hallmark sets: called first, then by p and |NES|
    picks = list(hm.assign(a=-hm["nes"].abs(), c=~hm["called"]).sort_values(["c", "pvalue", "a"]).head(3)["pathway"])
    rnk, res = running_es(symt, hallmark, picks)
    for k, t in enumerate(picks):
        sub = gs[1, k].subgridspec(3, 1, height_ratios=[3, 0.6, 1], hspace=0.05)
        a1, a2, a3 = (fig.add_subplot(sub[i]) for i in range(3))
        r = res[t]
        RES = np.asarray(r["RES"])
        a1.plot(RES, color=UP if r["es"] > 0 else DOWN, lw=1.3)
        a1.axhline(0, c="k", lw=0.4)
        a1.set_xlim(0, len(rnk))
        a1.set_xticks([])
        a1.set_ylabel("Running ES", fontsize=7)
        row = hm.set_index("pathway").loc[t]
        a1.set_title(f"{'CDE'[k]}  {short(t, 40)}\nNES={row['nes']:.2f}, GSEA q={fq(row['fdr'])}, perm q={fq(row['perm_padj'])}",
                     fontsize=8.5, loc="left")
        a2.vlines(r["hits"], 0, 1, lw=0.3, color="k")
        a2.set_xlim(0, len(rnk))
        a2.set_yticks([])
        a2.set_xticks([])
        a3.fill_between(range(len(rnk)), rnk.to_numpy(), color="0.6", lw=0)
        a3.axhline(0, c="k", lw=0.4)
        a3.set_xlim(0, len(rnk))
        a3.set_ylabel("Wald z", fontsize=7)
        a3.set_xlabel("Gene rank", fontsize=7)
    fig.tight_layout()
    save(fig, out)


def perm_inputs(vst_sym, meta_c, spec):
    g = (meta_c[spec["factor"]] == spec["numerator"]).astype(int).to_numpy()
    expr = vst_sym[meta_c.index]
    if spec.get("paired_by"):
        return expr, g, dict(pairs=meta_c[spec["paired_by"]].astype(str).to_numpy())
    cov = list(spec.get("covariates", []))
    if cov:
        covars = meta_c[cov].astype(str)
        strata = covars.agg("|".join, axis=1).to_numpy()
        return expr, g, dict(covars=covars, strata=strata)
    return expr, g, {}


# ---------------------------------------------------------------- 5. upstream regulators
ACT, INH = "#E07B39", "#3B7DD8"
ACT_L, INH_L = "#F4CBB0", "#BCD2F2"


def is_specific(reg):
    return reg["evidence"].str.startswith("network-specific") | reg["called"]


def fig_upstream(reg, symt, net, out, n=15, n_net=3):
    fig, (a, b) = plt.subplots(1, 2, figsize=(17, 7.5), gridspec_kw=dict(width_ratios=[1, 1.35]))
    d = reg[(reg["overlap_q"] < 0.05) & (reg["deg_targets"] >= 4)].assign(spec=lambda x: is_specific(x).astype(int))
    d = d.assign(az=d["activation_z"].abs()).sort_values(["spec", "az"], ascending=False).head(n)
    if d.empty:
        a.text(0.5, 0.5, "No regulator with overlap q < 0.05", ha="center", va="center", transform=a.transAxes)
        a.set_axis_off()
    else:
        d = d.iloc[::-1]
        col = [(ACT if sp else ACT_L) if z >= 2 else (INH if sp else INH_L) if z <= -2 else GREY
               for z, sp in zip(d["activation_z"], d["spec"])]
        y = np.arange(len(d))
        a.barh(y, d["activation_z"], color=col, edgecolor=["k" if c else "none" for c in d["called"]], linewidth=1.2)
        a.set_yticks(y, [f"{r} ({k} DEG targets, q{'' if q < 1e-3 else '='}{fq(q)})" for r, k, q in zip(d["regulator"], d["deg_targets"], d["overlap_q"])], fontsize=8)
        for v in (-2, 2):
            a.axvline(v, ls="--", c="k", lw=0.6)
        a.axvline(0, c="k", lw=0.5)
        a.set_xlabel("Activation z-score (IPA method, CollecTRI signs)")
    a.set_title("A  Upstream regulators: dark = network-specific, pale = not specific (top 15)", fontsize=10, loc="left")

    top = reg[(reg["state"] != "") & (reg["overlap_q"] < 0.05) & is_specific(reg)]
    top = top.reindex(top["activation_z"].abs().sort_values(ascending=False).index).head(n_net)
    b.set_axis_off()
    b.set_title("B  Network: top network-specific regulators and their DEG targets", fontsize=10, loc="left")
    if top.empty:
        b.text(0.5, 0.5, "No network-specific regulator with a predicted state", ha="center", va="center", transform=b.transAxes)
    else:
        lfc = symt.drop_duplicates("gene_id").set_index("gene_id")["log2fc"]
        edges, owner = [], {}
        for _, r in top.iterrows():
            tg = [x for x in (r["targets_up"] + "," + r["targets_down"]).split(",") if x]
            tg = sorted(tg, key=lambda x: -abs(lfc.get(x, 0)))[:18]
            for x in tg:
                owner.setdefault(x, r["regulator"])
                edges.append((r["regulator"], x))
        targets = sorted(owner, key=lambda x: ([*top["regulator"]].index(owner[x]), -lfc.get(x, 0)))
        ang = np.linspace(0, 2 * np.pi, len(targets), endpoint=False) + np.pi / 2
        pos = {x: (np.cos(t), np.sin(t)) for x, t in zip(targets, ang)}
        for r in top["regulator"]:
            own = [pos[x] for x in targets if owner[x] == r] or [(0, 0)]
            m = np.mean(own, axis=0)
            nm = np.hypot(*m)
            pos.setdefault(r, tuple(m / nm * 0.42) if nm > 0 else (0, 0))
        sign = dict(zip(zip(net["source"], net["target"]), net["weight"]))
        for rr, x in edges:
            pred = sign.get((rr, x), 1) * np.sign(lfc.get(x, 0))
            st = top.set_index("regulator").loc[rr, "activation_z"]
            ok = np.sign(pred) == np.sign(st)
            b.plot(*zip(pos[rr], pos[x]), c=(ACT if st > 0 else INH) if ok else "#D4B000", lw=0.9 if ok else 0.7,
                   ls="-" if ok else "--", alpha=0.75, zorder=1)
        for x in targets:
            v = lfc.get(x, 0)
            b.scatter(*pos[x], s=260, c=UP if v > 0 else DOWN, edgecolor="k", linewidth=0.4, zorder=2)
            px, py = pos[x]
            b.text(px * 1.13, py * 1.13, x, fontsize=7, ha="left" if px > 0.05 else "right" if px < -0.05 else "center",
                   va="center")
        for _, r in top.iterrows():
            px, py = pos[r["regulator"]]
            b.scatter(px, py, s=1500, c=ACT if r["activation_z"] > 0 else INH, marker="h", edgecolor="k", linewidth=1, zorder=3)
            b.text(px, py, f"{r['regulator']}\nz={r['activation_z']:.1f}", ha="center", va="center", fontsize=7.5, color="w",
                   fontweight="bold", zorder=4)
        b.set_xlim(-1.45, 1.45)
        b.set_ylim(-1.3, 1.3)
        b.set_aspect("equal")
        b.text(0, -1.27, "Targets: red = up, blue = down. Edges: solid = change matches the predicted state, dashed yellow = inconsistent.",
               ha="center", fontsize=7.5)
    fig.tight_layout()
    save(fig, out)


# ---------------------------------------------------------------- 6. literature tagging
def fig_literature(lit, contexts, out):
    ok = lit[(lit["status"] == "ok") & lit["role"].str.startswith("DEG")].copy()
    fig, ax = plt.subplots(figsize=(11, 6.5))
    if ok.empty:
        ax.text(0.5, 0.5, "Literature lookup returned no results", ha="center", va="center", transform=ax.transAxes)
        ax.set_axis_off()
        save(fig, out)
        return
    use_ctx = bool(contexts)
    yv = ok["papers_context"] if use_ctx else ok["papers_total"]
    y = np.log10(yv.astype(float) + 1)
    x = ok["log2FC"].astype(float)
    under = ok["understudied"].astype(bool)
    col = np.where(x > 0, UP, DOWN)
    rel = (ok["tag"] == "relation reported in context").to_numpy()
    ax.scatter(x[~under], y[~under], c=col[~under], s=46, edgecolor="k", linewidth=0.3)
    ax.scatter(x[under], y[under], facecolor="none", edgecolor=col[under], s=60, linewidth=1.4)
    if use_ctx and rel.any():
        ax.scatter(x[rel], y[rel], facecolor="none", edgecolor="k", s=150, linewidth=1.0)
    texts = [ax.text(a, b, g, fontsize=7) for a, b, g in zip(x, y, ok["gene"])]
    adjust_text(texts, ax=ax, arrowprops=dict(arrowstyle="-", color="0.5", lw=0.4))
    ax.axvline(0, c="k", lw=0.5)
    if use_ctx:
        ax.axhline(np.log10(1 + 1), c="0.6", ls=":", lw=0.7)
        lbl = " or ".join(c["name"] for c in contexts)
        ax.set_ylabel(f"Articles co-mentioning the gene and {lbl}\n(log10, PubTator3)")
        ax.text(ax.get_xlim()[1], 0.02, " not yet reported ", ha="right", va="bottom", fontsize=7, color="0.4")
    else:
        ax.set_ylabel("Articles mentioning the gene (log10, PubTator3)")
    ax.set_xlabel("log2 fold change")
    from matplotlib.lines import Line2D
    ax.legend(handles=[Line2D([], [], marker="o", ls="", mfc=UP, mec="k", label="up"),
                       Line2D([], [], marker="o", ls="", mfc=DOWN, mec="k", label="down"),
                       Line2D([], [], marker="o", ls="", mfc="none", mec="0.3", mew=1.4, label="understudied\n(< 50 articles overall)"),
                       Line2D([], [], marker="o", ls="", mfc="none", mec="k", ms=12, label="relation with the context\nextracted from ≥ 3 articles")],
              fontsize=8, loc="upper left", bbox_to_anchor=(1.01, 1), frameon=False)
    ax.set_title("Literature context of the top DEGs: genes near the bottom are changed here but rarely described in this context",
                 fontsize=10, loc="left")
    fig.tight_layout()
    save(fig, out)


def lit_table_html(lit, contexts):
    e = html.escape
    ctx_cols = [c["term"] for c in contexts]
    head = "<tr><th>Gene</th><th>Role</th><th>log2FC</th><th>Articles</th>" + "".join(
        f"<th>with {e(c)}</th><th>Relations</th>" for c in ctx_cols) + "<th>Top diseases (PubTator3 relations)</th><th>Key articles</th><th>Tag</th></tr>"
    rows = []
    for _, r in lit.iterrows():
        if r.get("status") != "ok":
            rows.append(f"<tr><td>{e(str(r['gene']))}</td><td>{e(str(r['role']))}</td><td colspan='{5 + 2 * len(ctx_cols)}' class=w>{e(str(r.get('status')))}</td></tr>")
            continue
        arts = r["articles"] if isinstance(r["articles"], list) else []
        al = "<br>".join(f"<a href='https://pubmed.ncbi.nlm.nih.gov/{e(a['pmid'])}/' target=_blank rel=noopener>PMID {e(a['pmid'])}</a> "
                         f"({e(a['year'])}, {e(a['journal'])}) {e(re.sub('<[^>]+>', '', a['title'])[:110])}" for a in arts)
        cells = "".join(f"<td>{int(r.get(f'papers_{c}', 0) or 0):,}</td><td>{e(str(r.get(f'relations_{c}', '') or ''))}</td>" for c in ctx_cols)
        tagv = e(str(r.get("tag") or "")) + (" · <b>understudied</b>" if r.get("understudied") else "")
        fc = "" if pd.isna(r["log2FC"]) else f"{r['log2FC']:.2f}"
        rows.append(f"<tr><td><b>{e(r['gene'])}</b></td><td>{e(r['role'])}</td><td>{fc}</td><td>{int(r['papers_total']):,}</td>{cells}"
                    f"<td>{e(str(r.get('top_diseases') or ''))}</td><td class=s>{al}</td><td>{tagv}</td></tr>")
    return f"<div class=tw><table class=lit>{head}{''.join(rows)}</table></div>"


def reg_lit_cell(lit, gene):
    if lit is None:
        return ""
    r = lit[lit["gene"] == gene]
    if r.empty:
        return "<span class=s>not tagged (not network-specific)</span>"
    r = r.iloc[0]
    if r.get("status") != "ok":
        return f"<span class=w>{html.escape(str(r.get('status')))}</span>"
    pc = r.get("papers_context")
    if pc is None or pd.isna(pc):
        return f"{int(r['papers_total']):,} articles"
    rel = ", ".join(str(r[c]) for c in r.index if str(c).startswith("relations_") and isinstance(r[c], str) and r[c])
    return f"{int(pc):,} with context{'; ' + html.escape(rel) if rel else ''} · <b>{html.escape(str(r['tag']))}</b>"


def reg_table_html(reg, lit=None, n=15):
    e = html.escape
    d = reg[reg["overlap_q"] < 0.05].assign(spec=lambda x: is_specific(x).astype(int))
    d = d.assign(az=d["activation_z"].abs()).sort_values(["spec", "az"], ascending=False).head(n)
    if d.empty:
        return "<p>No regulator with overlap q &lt; 0.05.</p>"
    head = ("<tr><th>Regulator</th><th>Predicted state</th><th>Activation z</th><th>Overlap q</th><th>DEG targets (consistent)</th>"
            "<th>Bias-corrected z</th><th>Network-null q (overlap / z)</th><th>Permutation q</th><th>Evidence</th><th>Regulator's own log2FC</th>"
            + ("<th>Literature (PubTator3)</th>" if lit is not None else "") + "<th>Targets up</th><th>Targets down</th></tr>")
    rows = "".join(
        f"<tr><td><b>{e(r['regulator'])}</b></td><td>{e(r['state'])}</td><td>{r['activation_z']:.2f}</td><td>{fq(r['overlap_q'])}</td>"
        f"<td>{r['deg_targets']} ({r['consistent']})</td><td>{r['z_bias_corrected']:.2f}</td><td>{fq(r['degnull_overlap_q'])} / {fq(r['degnull_z_q'])}</td><td>{'' if pd.isna(r['perm_padj']) else fq(r['perm_padj'])}</td><td>{e(r['evidence'])}</td>"
        f"<td>{'' if pd.isna(r['regulator_log2fc']) else format(r['regulator_log2fc'], '.2f')}</td>"
        + (f"<td class=s>{reg_lit_cell(lit, r['regulator'])}</td>" if lit is not None else "") +
        f"<td class=s>{e(r['targets_up'])}</td><td class=s>{e(r['targets_down'])}</td></tr>" for _, r in d.iterrows())
    return f"<div class=tw><table class=lit>{head}{rows}</table></div>"


# ---------------------------------------------------------------- main
def run(counts, smeta, ns, warns, project, refs, out, permutations=1000, n_mc=1000, pubtator=None):
    figs = out / "figures"
    hgnc = idmap.load_hgnc(Path(refs) / "hgnc_complete_set.txt")
    hallmark, go = mechanism.load_hallmark(refs), load_go(refs)
    collectri = upstream.load_collectri(refs, set(hgnc["symbol"]))
    entrez = dict(zip(hgnc["symbol"], hgnc["entrez_id"].fillna("")))
    contexts = [str(x).strip() for x in project.get("literature_context", []) if str(x).strip()][:literature.MAX_CONTEXTS]
    factor = project["contrasts"][0]["factor"]

    norm = normalize(counts, smeta)
    norm["size_factors"].to_frame().join(counts.sum().rename("library_size")).to_csv(out / "01_size_factors.tsv", sep="\t")
    norm["normed"].round(3).to_csv(out / "01_normalized_counts.tsv.gz", sep="\t")
    norm["vst"].round(4).to_csv(out / "01_vst.tsv.gz", sep="\t")
    pc, var = fig_normalization(norm, counts, smeta, factor, figs / "01_normalization_QC.png")
    pc.join(smeta).to_csv(out / "01_pca.tsv", sep="\t")
    mp = idmap.mapper(hgnc, ns)
    vst_sym = norm["vst"].copy()
    vst_sym.index = vst_sym.index.map(lambda x: mp.get(x, None))
    vst_sym = vst_sym[vst_sym.index.notna()]
    # duplicate symbols: keep the most expressed ID (same rule as the DE table)
    vst_sym = vst_sym.iloc[np.argsort(-vst_sym.mean(axis=1).to_numpy(), kind="stable")]
    vst_sym = vst_sym[~vst_sym.index.duplicated()]

    summary = dict(normalization=dict(genes_in=norm["genes_in"], genes_kept=norm["genes_kept"],
                                      size_factor_range=[float(norm["size_factors"].min()), float(norm["size_factors"].max())],
                                      pc_variance=[float(var[0]), float(var[1])]), contrasts={})
    sections = [("Normalization", [("01_normalization_QC",
                 f"Normalization QC on all {counts.shape[1]} samples ({norm['genes_kept']:,} of {norm['genes_in']:,} genes with ≥10 reads in ≥3 samples). "
                 "A: library size and detected genes. B: DESeq2 median-of-ratios size factors against library size. "
                 "C: per-sample distributions before (log2 raw counts) and after VST. D: sample-to-sample distances, clustered. "
                 f"E: PCA, colored by {factor}.")])]
    for c in project["contrasts"]:
        spec = dict(c, covariates=list(c.get("covariates", [])))
        m = smeta.copy()
        if c.get("paired_by"):
            m["patient"] = m[c["paired_by"]].astype(str)
            spec["paired"] = True
            spec["covariates"] = ["patient"] + [x for x in spec["covariates"] if x != c["paired_by"]]
        res, _, used, info = de.run_deseq(counts, m, spec)
        symt, mapinfo = idmap.to_symbols(res, hgnc, ns)
        cid = re.sub(r"[^A-Za-z0-9_.-]", "_", c["id"])
        symt.to_csv(out / f"02_{cid}.deg.tsv", sep="\t", index=False)
        vst_c = vst_sym[[s for s in used.index if s in vst_sym.columns]]
        nup, ndn = fig_deg(symt, vst_c, used, spec, figs / f"02_{cid}_DEG.png")

        ora = go_ora(symt, go)
        ora.to_csv(out / f"03_{cid}.go_ora.tsv", sep="\t", index=False)
        fig_go(ora, figs / f"03_{cid}_GO.png")

        hm = mechanism.prerank(symt, hallmark, permutations=permutations)
        bp = mechanism.prerank(symt, go["BP"], permutations=permutations)
        expr, g, kw = perm_inputs(vst_sym, used, c)
        nets = {"hallmark": perm_test.sets_to_net(hallmark), "go_bp": perm_test.sets_to_net(go["BP"]), "collectri": collectri}
        pres, pinfo = perm_test.permutation_scores(expr.loc[expr.index.isin(symt["gene_id"])], g, nets, n_mc=n_mc,
                                                   center=("hallmark", "go_bp"), min_n=dict(hallmark=15, go_bp=15, collectri=5),
                                                   max_n=dict(hallmark=500, go_bp=500, collectri=None), **kw)
        informative = pinfo["relabelings"] >= MIN_RELABELINGS
        pinfo["informative"] = bool(informative)
        hm = combine(hm, pres["hallmark"], "Hallmark", informative)
        bp = combine(bp, pres["go_bp"], "GO_BP", informative)
        pd.concat([hm, bp]).to_csv(out / f"04_{cid}.gsea.tsv", sep="\t", index=False)
        fig_gsea(symt, hm, bp, hallmark, figs / f"04_{cid}_GSEA.png", informative=informative)

        reg0 = upstream.upstream(symt, collectri)
        reg = upstream.add_permutation(upstream.degree_null(reg0, symt, collectri), pres["collectri"], informative)
        reg.to_csv(out / f"05_{cid}.upstream.tsv", sep="\t", index=False)
        fig_upstream(reg, symt, collectri, figs / f"05_{cid}_upstream.png")
        pred = reg[(reg["state"] != "") & (reg["overlap_q"] < 0.05) & is_specific(reg)]
        pred = pred.reindex(pred["activation_z"].abs().sort_values(ascending=False).index)

        lit_items, lit_info, lit_df = [], None, None
        if pubtator is not None:
            lit, ctx = literature.tag_genes(literature.select_genes(symt, pred), entrez, contexts, pubtator)
            pubtator.save()
            literature.to_tsv(lit, out / f"06_{cid}.literature.tsv")
            lit_df = lit
            fig_literature(lit, ctx, figs / f"06_{cid}_literature.png")
            ok = lit[lit["status"] == "ok"]
            lit_info = dict(genes=int(len(lit)), found=int(len(ok)), contexts=[dict(term=c["term"], entity=c["query"], concept=c["concept"]) for c in ctx],
                            not_yet_reported=sorted(ok.loc[ok["tag"] == "not yet reported in context", "gene"]) if ctx else [],
                            understudied=sorted(ok.loc[ok["understudied"].astype(bool), "gene"]), retrieved=literature.retrieved(),
                            api_calls=pubtator.calls, failed=int((lit["status"] != "ok").sum()),
                            tags={k: int(v) for k, v in ok["tag"].value_counts().items()} if ctx else {},
                            service_error=pubtator.last_error if pubtator.consecutive_failures >= literature.MAX_CONSECUTIVE_FAILURES else "")
            ctxs = ", ".join(f"{c['term']} (PubTator3 {c['concept']} {c['query']})" for c in ctx) or "none given (article counts are overall)"
            miss = ""
            if lit_info["failed"]:
                miss = (f" {lit_info['failed']} of {lit_info['genes']} genes could not be looked up"
                        + (f" because PubTator3 was unavailable ({lit_info['service_error']})" if lit_info["service_error"] else "")
                        + "; run the job again later to fill them in.")
            lit_items = [
                (f"06_{cid}_literature", f"Literature tagging (PubTator3, retrieved {lit_info['retrieved']}) of the top 25 up and 25 down DEGs and the "
                                         f"predicted upstream regulators. Context: {ctxs}. Hollow points: fewer than 50 articles overall; ringed points: PubTator3 extracted a "
                                         "relation between the gene and the context from ≥3 articles (others are co-mentions, often gene lists in full text). "
                                         "Counts are text-mined co-mentions: they show how much has been written, not whether the link is true." + miss),
                ("__html__", lit_table_html(lit, ctx))]

        go_sig = ora[(ora["padj"] < 0.05) & (ora["direction"] != "all")].groupby(["ontology", "direction"]).size()
        summary["contrasts"][c["id"]] = dict(
            de=info, mapping=mapinfo, up=nup, down=ndn,
            go_terms_q05={f"{o}_{d}": int(v) for (o, d), v in go_sig.items()},
            gsea=dict(hallmark_fdr05=int((hm["fdr"] < 0.05).sum()), hallmark_called=int(hm["called"].sum()),
                      gobp_fdr05=int((bp["fdr"] < 0.05).sum()), gobp_called=int(bp["called"].sum())),
            permutation=pinfo,
            upstream=dict(tested=int(len(reg)), overlap_q05=int((reg["overlap_q"] < 0.05).sum()),
                          predicted_any=int(((reg["state"] != "") & (reg["overlap_q"] < 0.05)).sum()),
                          activated=sorted(pred.loc[pred["activation_z"] > 0, "regulator"].head(10)),
                          inhibited=sorted(pred.loc[pred["activation_z"] < 0, "regulator"].head(10)),
                          called=sorted(reg.loc[reg["called"], "regulator"])),
            literature=lit_info,
            top_called=[dict(pathway=r["pathway"], nes=float(r["nes"])) for _, r in hm[hm["called"]].head(6).iterrows()])
        lbl = f"{c['numerator']} vs {c['denominator']}"
        floor = f"Permutation null: {pinfo['relabelings']} {'exact' if pinfo['exact'] else 'Monte Carlo'} relabelings, smallest p = {pinfo['min_p']:.3g}."
        if not informative:
            floor += (" That is too few for the permutation test to reach significance, so bars are colored by GSEA q<0.05 alone; "
                      "with this group size read GSEA as a ranking, not as confirmed findings.")
        sections.append((f"{c['id']}: {lbl}", [
            (f"02_{cid}_DEG", f"DEG ({info['design']}, n={info['groups']}, {info['genes_tested']:,} genes tested): "
                              f"{nup} up and {ndn} down at padj<0.05 and |log2FC|≥1. A: volcano. B: MA plot. C: top DEGs across the contrast's samples."),
            (f"03_{cid}_GO", "GO over-representation of up- and down-regulated DEGs (exact hypergeometric, BH over all three directions; "
                             "terms with 10–500 tested genes and ≥3 hits; up to 8 per direction). Point size and the number in brackets = DEG hits, color = -log10 q."),
            (f"04_{cid}_GSEA", "Preranked GSEA on the Wald statistic. Bars are colored only when the sample-permutation test agrees "
                               f"(GSEA q<0.05 and permutation q<0.05, same direction). {floor} C–E: running enrichment score for the top Hallmark sets."),
            (f"05_{cid}_upstream", "Upstream regulator analysis (IPA-style) on CollecTRI signed TF→target edges. Overlap q: hypergeometric enrichment "
                                   "of the TF's targets among DEGs (BH). Activation z = Σ sign(edge)·sign(log2FC) / √N over DEG targets; "
                                   "|z| ≥ 2 with ≥ 4 DEG targets gives a predicted state (orange = activated, blue = inhibited). Dark bars are network-specific: "
                                   "the TF beats 5,000 degree-preserving network shuffles on both overlap and z (BH q<0.05), i.e. it is not predicted merely "
                                   "because DEGs are genes that many TFs regulate or because most DEGs move one way "
                                   f"({(reg['deg_fraction_up'].iloc[0] if len(reg) else 0.5):.0%} of DEGs are up here). Pale bars fail that test; in null "
                                   "calibration the plain IPA call predicted as many regulators on shuffled networks as on the real one. A black outline means "
                                   "the sample-permutation footprint test also agrees (q<0.05, same sign). The network shows network-specific regulators only. "
                                   "A prediction says the expression changes fit what that regulator's activity would do; "
                                   "it does not show that the regulator changed."),
            ("__html__", reg_table_html(reg, lit_df)),
        ] + lit_items))
    return summary, sections


def lit_summary(li):
    if not li:
        return "off"
    if not li.get("contexts"):
        return f"{li['found']} of {li['genes']} genes (no context terms)"
    t = li.get("tags", {})
    s = (f"{t.get('relation reported in context', 0)} relation · {t.get('co-mentioned only', 0)} co-mentioned · "
         f"{t.get('not yet reported in context', 0)} not yet reported")
    return s + (f" <span class=w>({li['failed']} not looked up)</span>" if li.get("failed") else "")


def write_report(out, project, val, summary, sections, permutations):
    e = html.escape
    rows = "".join(
        f"<tr><td>{e(k)}</td><td>{e(str(v['de']['groups']))}</td><td>{v['de']['genes_tested']:,}</td><td>{v['up']}</td><td>{v['down']}</td>"
        f"<td>{sum(n for kk, n in v['go_terms_q05'].items() if kk.startswith('BP'))}</td>"
        f"<td>{v['gsea']['hallmark_fdr05']} → <b>{v['gsea']['hallmark_called']}</b></td>"
        f"<td>{v['gsea']['gobp_fdr05']} → <b>{v['gsea']['gobp_called']}</b></td>"
        f"<td>{v['permutation']['relabelings']}{' (exact)' if v['permutation']['exact'] else ''}"
        f"{'' if v['permutation']['informative'] else ' <span class=w>too few: GSEA only</span>'}</td>"
        f"<td>{v['upstream'].get('predicted_any', 0)} → <b>{len(v['upstream']['activated']) + len(v['upstream']['inhibited'])}</b>"
        f"{(': ' + e(', '.join((v['upstream']['activated'] + v['upstream']['inhibited'])[:6]))) if v['upstream']['activated'] or v['upstream']['inhibited'] else ''}</td>"
        f"<td>{lit_summary(v.get('literature'))}</td></tr>"
        for k, v in summary["contrasts"].items())
    body = "".join(f"<h2>{e(t)}</h2>" + "".join(
        cap if k == "__html__" else
        f"<figure><img src='{img(out / 'figures' / (k + '.png'))}' alt='{e(k)}'><figcaption>{e(cap)}</figcaption></figure>" for k, cap in figs)
        for t, figs in sections)
    nz = summary["normalization"]
    doc = f"""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><title>{e(project.get('project', 'OmicsMechanism'))}: standard workflow</title>
<meta name="viewport" content="width=device-width,initial-scale=1"><style>body{{font-family:system-ui,sans-serif;max-width:1200px;margin:auto;padding:16px;color:#222;line-height:1.45}}
table{{border-collapse:collapse;width:100%;font-size:13px}}td,th{{border:1px solid #ddd;padding:4px 6px;text-align:left}}th{{background:#f3f3f3}}
img{{max-width:100%}}figure{{margin:22px 0;border-top:1px solid #eee;padding-top:8px}}figcaption{{font-size:13px;color:#444}}.w{{color:#9a6700}}
.tw{{overflow-x:auto;margin:8px 0 18px}}table.lit{{font-size:12px}}table.lit td{{vertical-align:top}}.s{{font-size:11px;max-width:420px}}</style></head><body>
<h1>{e(project.get('project', 'OmicsMechanism'))}: standard workflow</h1>
<p>Normalization → DEG → GO → GSEA → upstream regulators → literature tagging. Input: {val['genes']:,} genes × {val['samples']} samples ({e(val['id_namespace'])}); {nz['genes_kept']:,} genes kept after filtering. Research use only.</p>
{''.join(f'<p class="w">Warning: {e(w)}</p>' for w in val['warnings'])}
<h2>Summary</h2><table><tr><th>Contrast</th><th>n</th><th>Genes tested</th><th>Up</th><th>Down</th><th>GO BP terms q&lt;0.05</th>
<th>Hallmark: GSEA q&lt;0.05 → called</th><th>GO BP: GSEA q&lt;0.05 → called</th><th>Permutation relabelings</th>
<th>Regulators: predicted → network-specific</th><th>Literature tags</th></tr>{rows}</table>
<p>"Called" means the gene-permutation GSEA (q&lt;0.05) and the sample-permutation test (q&lt;0.05) agree on the set and its direction.
"Network-specific" regulators beat degree-preserving network shuffles on both target overlap and activation z.</p>
{body}
<h2>Methods</h2><p>Genes with ≥10 reads in ≥3 samples were kept. Normalization: DESeq2 median-of-ratios size factors and variance-stabilizing
transformation (PyDESeq2, blind to design). Differential expression: PyDESeq2 Wald test per contrast (design shown per contrast; paired contrasts include the
patient term), unshrunk log2FC, Benjamini-Hochberg. IDs mapped to HGNC symbols. GO over-representation: OmicsMechanism engine.ora on MSigDB C5 GO
BP/CC/MF v2026.2.Hs, universe = tested genes, DEGs = padj&lt;0.05 and |log2FC|≥1. GSEA: gseapy preranked on the Wald statistic, Hallmark and GO BP
(15–500 genes, seed 7, {permutations} gene-set permutations), cross-checked by a sample-label permutation test (competitive mean-t score on VST
expression, labels permuted within covariate strata or swapped within pairs). Upstream regulators: CollecTRI (Müller-Dott et al. 2023, via OmniPath,
pinned by a hash of its signed edges) TF→target edges among tested genes, hypergeometric overlap with DEGs (BH), IPA activation z-score over DEG targets,
a degree-preserving network null (5,000 relabelings of DEG labels and signs among genes with similar numbers of regulating TFs; empirical overlap and
z p-values, BH; both q&lt;0.05 = network-specific) and the same sample-permutation test on the signed footprint score. Literature: PubTator3 (Wei et al. 2024) gene entities matched by NCBI Gene ID,
article counts for the gene alone and with each context entity, PubTator3 relation types and disease associations, ≤3 requests/s, cached; the retrieval
date is in summary.json. All other reference files are pinned by SHA256. All result tables are in this folder.</p>
<h2>Limitations</h2><ul>{''.join(f'<li>{e(x)}</li>' for x in LIMITS)}</ul></body></html>"""
    (out / "report.html").write_text(doc, encoding="utf-8")


def main():
    ap = argparse.ArgumentParser()
    for k in ("counts", "samples", "project", "refs", "output"):
        ap.add_argument(f"--{k}", required=True)
    ap.add_argument("--permutations", type=int, default=1000)
    ap.add_argument("--sample-permutations", type=int, default=1000)
    ap.add_argument("--no-literature", action="store_true", help="skip PubTator3 literature tagging (offline runs)")
    ap.add_argument("--literature-cache", help="JSON cache for PubTator3 responses")
    ap.add_argument("--literature-budget", type=float, default=1200,
                    help="seconds of PubTator3 lookups for the whole run; genes left over are reported as skipped")
    a = ap.parse_args()
    out = Path(a.output)
    out.mkdir(parents=True, exist_ok=False)
    (out / "figures").mkdir()
    project = json.loads(Path(a.project).read_text())
    try:
        counts, smeta, ns, warns = validate(read_table(a.counts), read_table(a.samples), project)
    except InputError as err:
        (out / "validation.json").write_text(json.dumps(dict(status="REJECTED", errors=str(err).split("; ")), indent=1))
        print("REJECTED:", err)
        sys.exit(2)
    val = dict(status="ACCEPTED", genes=int(len(counts)), samples=int(counts.shape[1]), id_namespace=ns, warnings=warns)
    client = None if a.no_literature or project.get("literature") is False else literature.PubTator(cache=a.literature_cache, budget=a.literature_budget)
    summary, sections = run(counts, smeta, ns, warns, project, a.refs, out, a.permutations, a.sample_permutations, client)
    val.update(summary)
    (out / "summary.json").write_text(json.dumps(val, indent=1, default=float))
    write_report(out, project, val, summary, sections, a.permutations)
    print(json.dumps({k: dict(up=v["up"], down=v["down"], gsea=v["gsea"], perm=v["permutation"]) for k, v in summary["contrasts"].items()}, indent=1))


if __name__ == "__main__":
    main()
