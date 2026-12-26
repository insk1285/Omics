"""Network-randomization null for the upstream regulator step.

    python -B real_data/upstream_null.py --de 02_x.deg.tsv [--de ...] --refs <refs> --output null.json \
        [--randomizations 50] [--seed 2026]

The sample-split null (null_check.py) yields almost no DEGs, so it cannot show how often the
regulator step fires when there IS a strong signal but the regulator is wrong. Here the real DE
table is kept and the CollecTRI network is randomized: every target gene is relabeled by one random
permutation of the tested genes. TF set sizes, edge signs and target sharing between TFs are kept;
only which genes the TFs regulate is broken. Every regulator that still gets a predicted state is a
false positive given this DEG list.

Two versions: "random" relabels across all tested genes; "degree" relabels only among genes with a
similar number of regulating TFs (in-degree bins), so genes that many TFs regulate (often the
strongly responding inflammatory genes) stay highly regulated. The degree version asks whether a TF
is specific beyond "DEGs tend to be heavily regulated genes", which the random version cannot. Reports the mean number of predicted, bias-robust predicted
(|bias-corrected z| >= 2) and overlap-significant TFs per randomization, next to the real network.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import idmap, upstream  # noqa: E402


def counts(reg):
    pred = (reg["overlap_q"] < 0.05) & (reg["state"] != "")
    return dict(tested=int(len(reg)), overlap_q05=int((reg["overlap_q"] < 0.05).sum()), predicted=int(pred.sum()),
                predicted_bias_robust=int((pred & ~reg["bias_flag"]).sum()))


def randomized(net, universe, rng, by_degree=False, bins=10):
    genes = np.array(sorted(universe))
    if not by_degree:
        m = dict(zip(genes, rng.permutation(genes)))
    else:
        deg = net[net["target"].isin(universe)].groupby("target").size().reindex(genes, fill_value=0)
        # untargeted genes form one bin; targeted genes are split into in-degree quantile bins
        b = pd.Series(-1, index=genes)
        t = deg[deg > 0]
        b[t.index] = pd.qcut(t.rank(method="first"), q=min(bins, len(t)), labels=False)
        m = {}
        for _, idx in b.groupby(b).groups.items():
            idx = np.array(idx)
            m.update(zip(idx, rng.permutation(idx)))
    r = net[net["target"].isin(universe)].copy()
    r["target"] = r["target"].map(m)
    return r.drop_duplicates(["source", "target"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--de", action="append", required=True)
    ap.add_argument("--refs", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--randomizations", type=int, default=50)
    ap.add_argument("--seed", type=int, default=2026)
    a = ap.parse_args()
    hgnc = idmap.load_hgnc(Path(a.refs) / "hgnc_complete_set.txt")
    net = upstream.load_collectri(a.refs, set(hgnc["symbol"]))
    out = {}
    for path in a.de:
        symt = pd.read_csv(path, sep="\t")
        universe = set(symt.dropna(subset=["log2fc"])["gene_id"])
        deg = ((symt["padj"] < 0.05) & (symt["log2fc"].abs() >= 1)).sum()
        real = counts(upstream.upstream(symt, net))
        res = dict(degs=int(deg), up_fraction=float((symt.loc[(symt["padj"] < 0.05) & (symt["log2fc"].abs() >= 1), "log2fc"] > 0).mean()),
                   real=real, randomizations=a.randomizations)
        for kind in ("random", "degree"):
            rng = np.random.default_rng(a.seed)
            df = pd.DataFrame([counts(upstream.upstream(symt, randomized(net, universe, rng, kind == "degree")))
                               for _ in range(a.randomizations)])
            res[kind] = dict(null_mean={k: float(df[k].mean()) for k in df}, null_max={k: int(df[k].max()) for k in df},
                             runs_with_any_predicted=int((df["predicted"] > 0).sum()),
                             runs_with_any_bias_robust=int((df["predicted_bias_robust"] > 0).sum()))
        out[Path(path).name] = res
        print(Path(path).name, json.dumps(out[Path(path).name]), flush=True)
    Path(a.output).write_text(json.dumps(dict(seed=a.seed, results=out), indent=1))


if __name__ == "__main__":
    main()
