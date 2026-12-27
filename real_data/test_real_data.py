"""Synthetic unit tests for the real-data workflow (no GEO data needed)."""
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import datasets, de, idmap, mechanism  # noqa: E402


class TestBH(unittest.TestCase):
    def test_matches_statsmodels(self):
        from statsmodels.stats.multitest import multipletests
        p = np.random.default_rng(1).uniform(size=500) ** 3
        np.testing.assert_allclose(de.bh(p), multipletests(p, method="fdr_bh")[1], rtol=0, atol=1e-12)


class TestIdMap(unittest.TestCase):
    def setUp(self):
        self.h = pd.DataFrame({"symbol": ["AAA", "BBB", "CCC"], "status": ["Approved"] * 3,
                               "ensembl_gene_id": ["ENSG1", "ENSG2", None], "entrez_id": ["1", "2", "3"],
                               "prev_symbol": ["OLD1", "OLDX", "OLDX|BBB"]})

    def test_previous_symbol_only_if_unambiguous(self):
        m = idmap.mapper(self.h, "HGNC_symbol")
        self.assertEqual(m["OLD1"], "AAA")
        self.assertNotIn("OLDX", m)          # maps to two approved symbols
        self.assertEqual(m["BBB"], "BBB")     # approved symbol wins over a previous symbol

    def test_collapse_keeps_highest_expression_and_reports_loss(self):
        d = pd.DataFrame({"gene_id": ["1", "2", "9"], "log2fc": [1, 2, 3], "statistic": [1, 2, 3],
                          "pvalue": [.1, .2, .3], "padj": [.1, .2, .3], "baseMean": [5, 50, 1]})
        out, info = idmap.to_symbols(d, self.h, "Entrez_gene")
        self.assertEqual(info, dict(input=3, unmapped=1, collapsed_duplicates=0, output=2))
        self.assertEqual(list(out["gene_id"]), ["BBB", "AAA"])


class TestULM(unittest.TestCase):
    def test_recovers_planted_regulator_and_sign(self):
        rng = np.random.default_rng(3)
        genes = [f"G{i}" for i in range(2000)]
        stat = pd.Series(rng.normal(size=2000), index=genes)
        act, rep = genes[:40], genes[40:80]
        stat[act] += 3
        stat[rep] -= 3
        net = pd.DataFrame({"source": ["TF_UP"] * 40 + ["TF_DOWN"] * 40 + ["TF_NULL"] * 40,
                            "target": act + act + genes[500:540],
                            "weight": [1.0] * 40 + [-1.0] * 40 + [1.0] * 40})
        r = mechanism.ulm(stat, net).set_index("source")
        self.assertGreater(r.loc["TF_UP", "score"], 10)
        self.assertLess(r.loc["TF_DOWN", "score"], -10)
        self.assertGreater(r.loc["TF_NULL", "pvalue"], 0.01)

    def test_min_targets(self):
        stat = pd.Series([1.0, 2.0, 3.0], index=["A", "B", "C"])
        net = pd.DataFrame({"source": ["T"] * 2, "target": ["A", "B"], "weight": [1.0, 1.0]})
        with self.assertRaises(KeyError):
            mechanism.ulm(stat, net)  # no regulator has >=5 targets -> empty result


class TestEngineContract(unittest.TestCase):
    def test_engine_rejects_sign_mismatch(self):
        d = pd.DataFrame({"gene_id": ["A", "B"], "log2fc": [1.0, -1.0], "statistic": [2.0, 2.0],
                          "pvalue": [.01, .01], "padj": [.02, .02]})
        with self.assertRaises(ValueError):
            mechanism.engine_ora(d, {"S": ["A"]})

    def test_engine_ora_runs_on_valid_table(self):
        d = pd.DataFrame({"gene_id": [f"G{i}" for i in range(50)], "log2fc": [2.0] * 10 + [0.1] * 40,
                          "statistic": [5.0] * 10 + [0.2] * 40, "pvalue": [1e-6] * 10 + [.8] * 40,
                          "padj": [1e-5] * 10 + [.9] * 40})
        r = mechanism.engine_ora(d, {"HIT": [f"G{i}" for i in range(8)], "MISS": [f"G{i}" for i in range(30, 40)]})
        up = r[r["direction"] == "up"].set_index("pathway")
        self.assertEqual(up.loc["HIT", "overlap"], 8)
        self.assertLess(up.loc["HIT", "padj"], up.loc["MISS", "padj"])


class TestDESeq(unittest.TestCase):
    def test_detects_planted_fold_change_and_orientation(self):
        rng = np.random.default_rng(5)
        n_g, mu = 300, rng.uniform(50, 500, 300)
        counts = pd.DataFrame(rng.negative_binomial(10, 10 / (10 + np.outer(mu, np.ones(8)))),
                              index=[f"G{i}" for i in range(n_g)], columns=[f"S{i}" for i in range(8)])
        counts.iloc[:20, 4:] = rng.negative_binomial(10, 10 / (10 + mu[:20, None] * 4 * np.ones((1, 4))))
        meta = pd.DataFrame({"condition": ["ctl"] * 4 + ["trt"] * 4}, index=counts.columns)
        spec = dict(id="t", factor="condition", numerator="trt", denominator="ctl", covariates=[])
        res, norm, m, info = de.run_deseq(counts, meta, spec)
        top = set(res.sort_values("pvalue")["gene_id"].head(20))
        self.assertGreaterEqual(len(top & {f"G{i}" for i in range(20)}), 17)
        self.assertGreater(res.set_index("gene_id").loc[[f"G{i}" for i in range(20)], "log2fc"].median(), 1.5)
        self.assertTrue((np.sign(res["log2fc"]) == np.sign(res["statistic"])).all())

    def test_requires_two_samples_per_group(self):
        counts = pd.DataFrame(np.ones((5, 3), int) * 20, columns=["a", "b", "c"], index=list("VWXYZ"))
        meta = pd.DataFrame({"condition": ["ctl", "ctl", "trt"]}, index=counts.columns)
        with self.assertRaises(ValueError):
            de.run_deseq(counts, meta, dict(id="t", factor="condition", numerator="trt", denominator="ctl"))


class TestDETableTier(unittest.TestCase):
    def _table(self, n=6000):
        rng = np.random.default_rng(0)
        lfc = rng.normal(size=n)
        p = rng.uniform(size=n)
        return pd.DataFrame({"gene_id": [f"G{i}" for i in range(n)], "log2fc": lfc, "statistic": lfc * 3,
                             "pvalue": p, "padj": np.minimum(p * 2, 1)})

    META = dict(species="Homo sapiens", statistic_type="wald_z", complete_tested_universe=True,
                numerator="a", denominator="b", id_namespace="HGNC_symbol")

    def test_accepts_complete_table(self):
        import de_table_tier
        errors, _ = de_table_tier.validate(self._table(), self.META)
        self.assertEqual(errors, [])

    def test_rejects_filtered_list_sign_mismatch_and_species(self):
        import de_table_tier
        t = self._table()
        t.loc[0, "statistic"] = -t.loc[0, "statistic"]
        errors, _ = de_table_tier.validate(t.head(300), dict(self.META, species="Mus musculus"))
        text = " ".join(errors)
        for needle in ("Homo sapiens", "signs disagree", "complete tested universe"):
            self.assertIn(needle, text)


class TestMCP(unittest.TestCase):
    def test_scores_are_marker_means_and_skip_low_coverage(self):
        import deconvolution
        expr = pd.DataFrame([[1, 3], [3, 5], [5, 7], [9, 9]], index=["A", "B", "C", "D"], columns=["s1", "s2"], dtype=float)
        sc, cover = deconvolution.mcp_scores(expr, {"Pop": ["A", "B", "C", "X"], "Low": ["D", "Y", "Z"]})
        self.assertEqual(list(sc.index), ["Pop"])
        self.assertEqual(list(sc.loc["Pop"]), [3.0, 5.0])
        self.assertEqual(cover, {"Pop": "3/4", "Low": "1/3"})


class TestRawTier(unittest.TestCase):
    def test_lane_and_transcript_summing_and_reference_comparison(self):
        import gzip
        import raw_tier
        with tempfile.TemporaryDirectory() as t:
            t = Path(t)
            fa = t / "tx.fa.gz"
            with gzip.open(fa, "wt") as fh:
                fh.write(">ENST1|ENSG1|-|-|A-201|GENEA|100|protein_coding|\nACGT\n")
                fh.write(">ENST2|ENSG1|-|-|A-202|GENEA|100|protein_coding|\nACGT\n")
                fh.write(">ENST3|ENSG2|-|-|B-201|GENEB|100|lncRNA|\nACGT\n")
            for name, rows in (("r1", [("ENST1", 10.4), ("ENST2", 5.0), ("ENST3", 1.0)]),
                               ("r2", [("ENST1", 4.0), ("ENST2", 0.0), ("ENST3", 2.2)])):
                (t / f"{name}.sf").write_text("Name\tNumReads\n" + "".join(f"{a}\t{b}\n" for a, b in rows))
            counts, unmapped = raw_tier.gene_counts({"S1": [t / "r1.sf", t / "r2.sf"]}, raw_tier.tx2gene_from_gencode(fa))
            self.assertEqual(counts.loc["GENEA", "S1"], 19)   # 10.4 + 5 + 4 = 19.4 -> 19
            self.assertEqual(counts.loc["GENEB", "S1"], 3)    # 1 + 2.2 = 3.2 -> 3
            self.assertEqual(unmapped, 0)
            ref = pd.DataFrame({"S1": [20, 3]}, index=["GENEA", "GENEB"])
            cmp, shared = raw_tier.compare_to_reference(counts, ref, min_count=0)
            self.assertEqual(shared, 2)
            self.assertAlmostEqual(cmp.loc[0, "spearman"], 1.0)

    def test_run_grouping(self):
        import raw_tier
        with tempfile.TemporaryDirectory() as t:
            p = Path(t) / "ena.tsv"
            p.write_text("run_accession\tsample_title\tfastq_ftp\tfastq_bytes\nR2\tS_a\tx\t1\nR1\tS_a\tx\t1\nR1\tS_a\tx\t1\nR3\tT_b\tx\t1\n")
            groups, _ = raw_tier.runs_by_sample(p, "^S_")
            self.assertEqual(groups, {"S_a": ["R1", "R2"]})


class TestCustomerInput(unittest.TestCase):
    def _inputs(self):
        rng = np.random.default_rng(2)
        genes = [f"ENSG{i:011d}.{i % 3 + 1}" for i in range(12000)]
        counts = pd.DataFrame(rng.poisson(50, (12000, 6)), columns=[f"s{i}" for i in range(6)])
        counts.insert(0, "gene_id", genes)
        samples = pd.DataFrame({"sample_id": [f"s{i}" for i in range(6)], "condition": ["A"] * 3 + ["B"] * 3})
        project = {"species": "Homo sapiens", "contrasts": [{"id": "B_vs_A", "factor": "condition", "numerator": "B", "denominator": "A"}]}
        return counts, samples, project

    def test_detects_namespace_and_strips_versions(self):
        import customer_run
        counts, samples, project = self._inputs()
        c, m, ns, warns = customer_run.validate(counts, samples, project)
        self.assertEqual(ns, "Ensembl_gene")
        self.assertTrue(c.index[0].startswith("ENSG") and "." not in c.index[0])
        self.assertEqual(customer_run.detect_namespace(["7157", "672", "1956"]), "Entrez_gene")
        self.assertEqual(customer_run.detect_namespace(["TP53", "BRCA1", "EGFR"]), "HGNC_symbol")

    def test_rejects_normalized_values_missing_samples_and_small_groups(self):
        import customer_run
        counts, samples, project = self._inputs()
        bad = counts.copy()
        bad["s0"] = bad["s0"] * 1.5 + 0.1
        with self.assertRaisesRegex(customer_run.InputError, "raw integers"):
            customer_run.validate(bad, samples, project)
        with self.assertRaisesRegex(customer_run.InputError, "missing from the count table"):
            customer_run.validate(counts.drop(columns=["s5"]), samples, project)
        small = samples.assign(condition=["A"] * 5 + ["B"])
        with self.assertRaisesRegex(customer_run.InputError, "need >= 2"):
            customer_run.validate(counts, small, project)
        with self.assertRaisesRegex(customer_run.InputError, "Homo sapiens"):
            customer_run.validate(counts, samples, dict(project, species="Mus musculus"))


class TestChecksums(unittest.TestCase):
    def test_rejects_modified_raw_file(self):
        with tempfile.TemporaryDirectory() as t:
            rel = "GSE152418/GSE152418_series_matrix.txt.gz"
            (Path(t) / "GSE152418").mkdir()
            (Path(t) / rel).write_bytes(b"tampered")
            with self.assertRaises(ValueError):
                datasets.verified_bytes(t, rel)


class TestPermutation(unittest.TestCase):
    def test_ols_t_matches_welch_free_t_test(self):
        from scipy import stats
        import perm_test
        rng = np.random.default_rng(1)
        Y = rng.normal(size=(30, 10))
        g = np.array([0] * 5 + [1] * 5)
        t = perm_test.ols_t(Y, perm_test.design(g, pd.DataFrame(index=range(10))), -1)
        ref = stats.ttest_ind(Y[:, 5:], Y[:, :5], axis=1).statistic
        np.testing.assert_allclose(t, ref, rtol=1e-10)

    def test_relabeling_counts_exact_and_paired(self):
        import perm_test
        g = np.array([0] * 4 + [1] * 4)
        self.assertEqual(sum(1 for _ in perm_test.relabelings(g)), 70)
        pairs = np.repeat(["a", "b", "c", "d"], 2)
        self.assertEqual(sum(1 for _ in perm_test.relabelings(np.tile([0, 1], 4), pairs=pairs)), 16)
        self.assertEqual(perm_test.n_relabelings(np.array([0] * 3 + [1] * 3)), (20, True))

    def test_planted_set_found_and_null_set_not(self):
        import perm_test
        rng = np.random.default_rng(3)
        genes = [f"G{i}" for i in range(400)]
        X = pd.DataFrame(rng.normal(size=(400, 16)), index=genes)
        g = np.array([0] * 8 + [1] * 8)
        X.iloc[:30, 8:] += 1.5
        sets = {"PLANTED": genes[:30], "NULL": genes[200:230]}
        res, info = perm_test.permutation_scores(X, g, {"s": perm_test.sets_to_net(sets)}, center=("s",), n_mc=500)
        r = res["s"].set_index("source")
        self.assertLess(r.loc["PLANTED", "perm_p"], 0.01)
        self.assertGreater(r.loc["NULL", "perm_p"], 0.05)
        self.assertFalse(info["exact"])

    def test_combined_call_needs_both_tests_unless_uninformative(self):
        import standard_workflow as sw
        gsea = pd.DataFrame({"pathway": ["A", "B", "C"], "nes": [2.0, 2.0, -2.0], "pvalue": 0.001, "fdr": [0.01, 0.01, 0.01],
                             "lead_genes": ""})
        perm = pd.DataFrame({"source": ["A", "B", "C"], "score": [0.5, 0.5, 0.5], "null_z": 0.0,
                             "perm_p": 0.001, "perm_padj": [0.01, 0.2, 0.01]})
        self.assertEqual(list(sw.combine(gsea, perm, "x")["called"]), [True, False, False])  # B: perm q, C: sign
        self.assertEqual(list(sw.combine(gsea, perm, "x", informative=False)["called"]), [True, True, True])


if __name__ == "__main__":
    unittest.main()


class TestUpstream(unittest.TestCase):
    def setUp(self):
        import upstream
        self.up = upstream
        genes = [f"G{i}" for i in range(200)]
        lfc = np.zeros(200)
        lfc[:20] = 2.0      # G0-G19 up
        lfc[20:30] = -2.0   # G20-G29 down
        padj = np.where(lfc != 0, 1e-4, 0.5)
        self.symt = pd.DataFrame(dict(gene_id=genes, log2fc=lfc, padj=padj))
        rows = [("TFA", f"G{i}", 1.0) for i in range(10)] + [("TFA", f"G{i}", 1.0) for i in range(100, 110)]
        rows += [("TFB", f"G{i}", -1.0) for i in range(20, 26)] + [("TFB", f"G{i}", 1.0) for i in range(110, 120)]
        rows += [("TFC", f"G{i}", 1.0) for i in (0, 20, 1, 21)]
        self.net = pd.DataFrame(rows, columns=["source", "target", "weight"])

    def test_z_and_overlap(self):
        from scipy import stats
        r = self.up.upstream(self.symt, self.net).set_index("regulator")
        # TFA: 10 DEG targets, all activating edges on up genes -> z = 10/sqrt(10)
        self.assertAlmostEqual(r.loc["TFA", "activation_z"], 10 / np.sqrt(10))
        self.assertEqual(r.loc["TFA", "state"], "Activated")
        self.assertAlmostEqual(r.loc["TFA", "overlap_p"], stats.hypergeom.sf(9, 200, 20, 30))
        # TFB: repressing edges on down genes -> predicted activated
        self.assertAlmostEqual(r.loc["TFB", "activation_z"], 6 / np.sqrt(6))
        # TFC: 2 consistent, 2 inconsistent -> z = 0, no state
        self.assertEqual(r.loc["TFC", "activation_z"], 0)
        self.assertEqual(r.loc["TFC", "state"], "")
        self.assertTrue((r["overlap_q"] >= r["overlap_p"]).all())

    def test_bias_correction(self):
        r = self.up.upstream(self.symt, self.net).set_index("regulator")
        p_up = 20 / 30
        mu = 2 * p_up - 1
        exp = (10 * (1 - mu)) / np.sqrt(10 * (1 - mu ** 2))
        self.assertAlmostEqual(r.loc["TFA", "z_bias_corrected"], exp)

    def test_degree_null_separates_specific_from_hub_tfs(self):
        # 400 genes; 40 "hub" genes are targets of 30 popular TFs and are mostly DEG (up);
        # TFS's own 8 targets are low-degree genes that are DEG; TFH's targets are only hubs.
        rng = np.random.default_rng(3)
        genes = [f"G{i}" for i in range(400)]
        lfc = np.zeros(400)
        lfc[:30] = 2.0                 # hubs 0-29 up (hubs 30-39 unchanged)
        lfc[100:108] = 2.0             # TFS-specific targets up
        padj = np.where(lfc != 0, 1e-4, 0.5)
        symt = pd.DataFrame(dict(gene_id=genes, log2fc=lfc, padj=padj))
        rows = [(f"POP{j}", f"G{i}", 1.0) for j in range(30) for i in rng.choice(40, 20, replace=False)]
        rows += [("TFH", f"G{i}", 1.0) for i in range(0, 40, 2)]
        rows += [("TFS", f"G{i}", 1.0) for i in range(100, 108)] + [("TFS", f"G{i}", 1.0) for i in range(200, 204)]
        rows += [(f"BG{j}", f"G{i}", 1.0) for j in range(20) for i in rng.choice(np.arange(100, 400), 10, replace=False)]
        net = pd.DataFrame(rows, columns=["source", "target", "weight"]).drop_duplicates(["source", "target"])
        r = self.up.upstream(symt, net)
        self.assertEqual(r.set_index("regulator").loc["TFH", "state"], "Activated")   # plain IPA call fires on the hub TF
        d = self.up.degree_null(r, symt, net, n=2000).set_index("regulator")
        self.assertLess(d.loc["TFS", "degnull_z_q"], 0.05)
        self.assertLess(d.loc["TFS", "degnull_overlap_q"], 0.05)
        self.assertGreater(d.loc["TFH", "degnull_overlap_q"], 0.05)
        perm = pd.DataFrame(dict(source=d.index, score=1.0, perm_p=0.01, perm_padj=0.01))
        ev = self.up.add_permutation(d.reset_index(), perm, True).set_index("regulator")
        self.assertTrue(ev.loc["TFS", "called"])
        self.assertFalse(ev.loc["TFH", "called"])
        self.assertTrue(ev.loc["TFH", "evidence"].startswith("not specific"))

    def test_edge_pin(self):
        rows = [("A", "B", "1", "0"), ("A", "C", "0", "1")]
        self.assertEqual(self.up.edges_digest(rows), self.up.edges_digest(sorted(rows)))
        with tempfile.TemporaryDirectory() as d:
            (Path(d) / self.up.COLLECTRI_FILE).write_text("source_genesymbol\ttarget_genesymbol\tconsensus_stimulation\tconsensus_inhibition\nA\tB\t1\t0\n")
            with self.assertRaises(RuntimeError):
                self.up.load_collectri(d, {"A", "B"})


class TestLiterature(unittest.TestCase):
    def fake(self, url):
        import urllib.parse
        q = urllib.parse.parse_qs(urllib.parse.urlparse(url).query)
        self.urls.append(url)
        if "/entity/autocomplete/" in url:
            if q["concept"][0] == "gene":
                s = q["query"][0]
                if s == "NOPE":
                    return []
                return [dict(_id=f"@GENE_{s}X", db_id="999", name=s + "X"), dict(_id=f"@GENE_{s}", db_id=f"1{len(s)}", name=s)]
            if q["concept"][0] == "disease" and q["query"][0] == "COVID-19":
                return [dict(_id="@DISEASE_COVID_19", name="COVID-19", match="Matched on name <m>COVID-19</m>")]
            return []
        if "/search/" in url:
            text = q["text"][0]
            n = 0 if "RARE" in text and "AND" in text else 7 if "AND" in text else 30 if "RARE" in text else 500
            return dict(count=n, results=[dict(pmid=1, title="t", journal="J", date="2024-01-01")] if n else [])
        if "/relations" in url:
            if q.get("e2") == ["DISEASE"]:
                return [dict(type="associate", source="@DISEASE_Flu", target="@GENE_X", publications=3)]
            return [dict(type="stimulate", source="a", target="b", publications=2)]
        raise AssertionError(url)

    def test_tagging(self):
        import literature
        self.urls = []
        c = literature.PubTator(rate=1000, opener=self.fake)
        genes = pd.DataFrame(dict(gene=["IFIT1", "RARE", "NOPE"], role="DEG up", log2FC=[3.0, 2.0, 1.0], padj=[1e-5] * 3))
        entrez = {"IFIT1": "15", "RARE": "14", "NOPE": "14"}
        df, ctx = literature.tag_genes(genes, entrez, ["COVID-19", "lung"], c)
        self.assertEqual(ctx[0]["query"], "@DISEASE_COVID_19")
        self.assertEqual(ctx[1]["concept"], "text")
        r = df.set_index("gene")
        self.assertEqual(r.loc["IFIT1", "pubtator_entity"], "@GENE_IFIT1")   # matched on the Entrez ID, not the first hit
        self.assertEqual(r.loc["IFIT1", "papers_COVID-19"], 7)
        self.assertEqual(r.loc["IFIT1", "tag"], "co-mentioned only")   # relation in 2 articles < 3
        self.assertEqual(r.loc["IFIT1", "relation_papers_context"], 2)
        self.assertEqual(r.loc["RARE", "tag"], "not yet reported in context")
        self.assertTrue(r.loc["RARE", "understudied"])
        self.assertEqual(r.loc["NOPE", "status"], "gene not found in PubTator3")
        n = len(self.urls)
        literature.tag_genes(genes, entrez, ["COVID-19", "lung"], c)   # second pass served from cache
        self.assertEqual(len(self.urls), n)

    def test_failure_is_recorded(self):
        import literature
        import urllib.error

        def broken(url):
            raise urllib.error.URLError("offline")
        c = literature.PubTator(rate=1000, opener=broken)
        literature.time.sleep, orig = (lambda s: None), literature.time.sleep
        try:
            df, _ = literature.tag_genes(pd.DataFrame(dict(gene=["A"], role="DEG up", log2FC=[1.0], padj=[0.01])), {}, [], c)
        finally:
            literature.time.sleep = orig
        self.assertTrue(df.loc[0, "status"].startswith("lookup failed"))


class TestLiteratureBudget(unittest.TestCase):
    def test_budget_marks_rest_as_skipped(self):
        import literature
        c = literature.PubTator(rate=1000, opener=lambda url: [] if "autocomplete" in url else {"count": 1, "results": []},
                                budget=1e-9)
        df, _ = literature.tag_genes(pd.DataFrame(dict(gene=["A", "B"], role="DEG up", log2FC=[1.0, 2.0], padj=[0.01, 0.01])),
                                     {}, [], c)
        self.assertTrue((df["status"] == "skipped: literature time limit reached").all())


class TestLiteratureRobustness(unittest.TestCase):
    def test_partial_highlight_is_not_a_match(self):
        import literature
        self.assertEqual(literature.matched_terms("Matched on name <m>Lung</m> Neoplasms"), {"lung neoplasms"})
        self.assertIn("covid-19", literature.matched_terms("Matched on name <m>COVID-19</m>"))
        c = literature.PubTator(rate=1000, opener=lambda url: [dict(_id="@DISEASE_Lung_Neoplasms", name="Lung Neoplasms",
                                                                     match="Matched on name <m>Lung</m> Neoplasms")])
        self.assertEqual(c.context_entity("lung")["concept"], "text")

    def test_outage_stops_after_a_few_failures(self):
        import literature
        import urllib.error
        calls = []

        def down(url):
            calls.append(url)
            raise urllib.error.HTTPError(url, 503, "no healthy upstream", None, None)
        orig = literature.time.sleep
        literature.time.sleep = lambda s: None
        try:
            c = literature.PubTator(rate=1000, opener=down)
            genes = pd.DataFrame(dict(gene=[f"G{i}" for i in range(20)], role="DEG up", log2FC=1.0, padj=0.01))
            df, ctx = literature.tag_genes(genes, {}, ["COVID-19"], c, workers=1)
        finally:
            literature.time.sleep = orig
        self.assertEqual(ctx[0]["concept"], "text (entity lookup failed)")
        self.assertTrue(df["status"].str.startswith("skipped: PubTator3 unavailable (HTTP 503)").sum() >= 15)
        self.assertLess(len(calls), 4 * (literature.MAX_CONSECUTIVE_FAILURES + 1))

    def test_maintenance_on_search_only(self):
        """2026-12-27: autocomplete worked while search and relations answered HTTP 400 'updating the Database'.
        Successes on one endpoint must not hide failures on another, and the reason reaches the report."""
        import io
        import literature
        import urllib.error
        calls = []

        def opener(url):
            calls.append(url)
            if "/entity/autocomplete/" in url:
                q = urllib.parse.parse_qs(urllib.parse.urlsplit(url).query)["query"][0]
                return [dict(_id=f"@GENE_{q}", name=q, db_id="1", match=f"Matched on name <m>{q}</m>")]
            body = io.BytesIO(b'{"detail":"We are currently updating the Database. Please try again later"}')
            raise urllib.error.HTTPError(url, 400, "Bad Request", None, body)
        c = literature.PubTator(rate=1000, opener=opener)
        genes = pd.DataFrame(dict(gene=[f"G{i}" for i in range(20)], role="DEG up", log2FC=1.0, padj=0.01))
        df, _ = literature.tag_genes(genes, {}, [], c, workers=1)
        self.assertTrue(c.down)
        self.assertIn("updating the Database", c.last_error)
        self.assertTrue(df["status"].str.startswith("skipped: PubTator3 unavailable (HTTP 400: We are currently").all())
        self.assertLess(len(calls), 5)

    def test_one_rejected_relation_query_is_not_an_outage(self):
        import literature
        import urllib.error

        def opener(url):
            if "/relations" in url:
                raise urllib.error.HTTPError(url, 400, "Bad Request", None, None)
            return [] if "/entity/" in url else dict(count=7, results=[])
        c = literature.PubTator(rate=1000, opener=opener)
        self.assertEqual(c.relations("@GENE_A", "@DISEASE_B"), [])
        self.assertFalse(c.down)
