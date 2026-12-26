"""Null calibration of the GSEA step: random splits of one homogeneous group.

    python -B real_data/null_check.py --counts c.tsv --samples s.tsv --group-col condition \
        --group Healthy --refs <refs> --output null.json [--splits 5]

Every split is a fake contrast with no true biology, so every set called at q < 0.05 is a false
positive. Compares gseapy preranked GSEA (gene-set permutation) with the sample-label permutation
test and with the combined call used in standard_workflow.py, and counts upstream regulators
(upstream.py) that get a predicted state, a bias-robust state, or a full call.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import de, idmap, mechanism, perm_test, upstream  # noqa: E402
from customer_run import detect_namespace, read_table  # noqa: E402
from standard_workflow import combine, load_go, normalize  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    for k in ("counts", "samples", "group-col", "group", "refs", "output"):
        ap.add_argument(f"--{k}", required=True)
    ap.add_argument("--splits", type=int, default=5)
    ap.add_argument("--seed", type=int, default=2026)
    a = ap.parse_args()
    counts = read_table(a.counts)
    counts = counts.set_index(counts.columns[0])
    ns = detect_namespace(counts.index)
    if ns == "Ensembl_gene":
        counts.index = counts.index.str.replace(r"\.\d+$", "", regex=True)
    samples = read_table(a.samples).astype({"sample_id": str}).set_index("sample_id")
    keep = samples.index[samples[a.group_col] == a.group]
    counts = counts[keep]
    hgnc = idmap.load_hgnc(Path(a.refs) / "hgnc_complete_set.txt")
    hallmark, go = mechanism.load_hallmark(a.refs), load_go(a.refs)
    collectri = upstream.load_collectri(a.refs, set(hgnc["symbol"]))
    vst = normalize(counts, samples.loc[keep])["vst"]
    mp = idmap.mapper(hgnc, ns)
    vst.index = vst.index.map(lambda x: mp.get(x, None))
    vst = vst[vst.index.notna()]
    vst = vst.iloc[np.argsort(-vst.mean(axis=1).to_numpy(), kind="stable")]
    vst = vst[~vst.index.duplicated()]
    rng = np.random.default_rng(a.seed)
    rows = []
    for i in range(a.splits):
        perm = rng.permutation(keep)
        half = len(perm) // 2
        meta = pd.DataFrame({"fake": ["B"] * half + ["A"] * (len(perm) - half)}, index=perm)
        spec = dict(id=f"split{i}", factor="fake", numerator="A", denominator="B", covariates=[])
        res, _, used, info = de.run_deseq(counts, meta, spec)
        symt, _ = idmap.to_symbols(res, hgnc, ns)
        g = (used["fake"] == "A").astype(int).to_numpy()
        expr = vst.loc[vst.index.isin(symt["gene_id"]), used.index]
        pres, pinfo = perm_test.permutation_scores(expr, g, {"hallmark": perm_test.sets_to_net(hallmark),
                                                             "go_bp": perm_test.sets_to_net(go["BP"]), "collectri": collectri},
                                                   center=("hallmark", "go_bp"), min_n=dict(hallmark=15, go_bp=15, collectri=5),
                                                   max_n=dict(hallmark=500, go_bp=500, collectri=None), seed=11 + i)
        row = dict(split=i, n=info["groups"], degs=int(((symt.padj < 0.05) & (symt.log2fc.abs() >= 1)).sum()))
        for name, sets, key in (("Hallmark", hallmark, "hallmark"), ("GO_BP", go["BP"], "go_bp")):
            m = combine(mechanism.prerank(symt, sets), pres[key], name)
            row[f"{name}_sets"] = int(len(m))
            row[f"{name}_gsea_q05"] = int((m["fdr"] < 0.05).sum())
            row[f"{name}_perm_q05"] = int((m["perm_padj"] < 0.05).sum())
            row[f"{name}_called"] = int(m["called"].sum())
        reg0 = upstream.upstream(symt, collectri)
        reg = upstream.add_permutation(upstream.degree_null(reg0, symt, collectri), pres["collectri"], True)
        pred = (reg["overlap_q"] < 0.05) & (reg["state"] != "")
        row.update(TF_tested=int(len(reg)), TF_overlap_q05=int((reg["overlap_q"] < 0.05).sum()), TF_predicted=int(pred.sum()),
                   TF_predicted_bias_robust=int((pred & ~reg["bias_flag"]).sum()), TF_perm_q05=int((pres["collectri"]["perm_padj"] < 0.05).sum()),
                   TF_called=int(reg["called"].sum()))
        rows.append(row)
        print(row, flush=True)
    df = pd.DataFrame(rows)
    out = dict(group=a.group, samples=int(len(keep)), splits=rows,
               mean={c: float(df[c].mean()) for c in df.columns if c.endswith(("q05", "called", "degs", "predicted", "robust", "tested"))})
    Path(a.output).write_text(json.dumps(out, indent=1, default=str))
    print(json.dumps(out["mean"], indent=1))


if __name__ == "__main__":
    main()
