# Upstream regulator null calibration, 2026-12-26 (OMA-12)

Branch `feat/web-intake`. Inputs: the Standard workflow DE tables of GSE147507 (4 cell-line contrasts), GSE152418 (COVID-19 vs healthy PBMC) and GSE91061 (3 melanoma contrasts), from the 2026-12-09 run (not committed). Refs pinned as in `real_data/refs_manifest.json`; CollecTRI by signed-edge hash.

1. `null_pbmc_healthy_splits.json`. `null_check.py` was run on 5 random 8 vs 9 splits of the 17 healthy PBMC samples (seed 2026).
   - About 1.6 DEGs per split, so no TF reached ≥3 DEG targets: 0 predicted and 0 called.
   - This null is too weak to test the regulator step.
2. `network_shuffle_null.json`. `upstream_null.py` kept each real DEG list and shuffled the CollecTRI targets 50 times.
   - `random`: targets relabeled across all tested genes. The plain IPA call (overlap q<0.05, |z|≥2) predicted 0–0.2 TFs per shuffle, against 60–181 on the real network.
   - `degree`: targets relabeled only among genes regulated by a similar number of TFs. The plain IPA call predicted about as many TFs as on the real network (for example, 72 vs 60 for A549-ACE2 ruxolitinib).
   - So the plain call is not specific: it fires for any TF whose targets are popular, heavily regulated genes. The IPA bias-corrected z does not fix this.
3. Fix: `upstream.degree_null`. Each TF gets an empirical p for overlap and for z against 5,000 degree-preserving relabelings of the DEG labels and signs, with BH across TFs. A regulator is "network-specific" when both q < 0.05.
   - `degree_null_calibration.json`: on 20 shuffled networks for each of 4 contrasts, the plain call predicted 58–170 TFs per network. The network-specific call made 0 calls in all 80.
   - Raw p<0.05 occurred for 6.5–8.1% of TFs, slightly above the nominal 5% before BH.
4. `network_specific_real.json`: real networks, plain IPA predictions → network-specific.

   | Contrast | Plain IPA → specific | Network-specific regulators |
   |---|---|---|
   | A549-ACE2 ruxolitinib vs SARS-CoV-2 | 60 → 12 | STAT1/2/3 and IRF1/2/3/7/9 predicted **inhibited** (ruxolitinib is a JAK inhibitor) |
   | Calu-3 SARS-CoV-2 | 181 → 10 | STAT1/2, IRF1/9 (ISGF3 axis), NF-κB activated |
   | NHBE SARS-CoV-2 | 76 → 7 | STAT1, STAT3, CEBPD/G, HSF1, ELF3, NR4A3 |
   | PBMC COVID-19 vs healthy | 95 → 8 | E2F1–4 (proliferating plasmablasts), GATA1 (erythroid), FLI1, BCL11A, KMT2E |
   | A549-ACE2 SARS-CoV-2; melanoma ×3 | 68 / 0 / 8 / 1 → 0 | none |

   Before the fix, the PBMC "called" list (also passing the sample-permutation test) held 69 TFs, including MYOD1, NKX2-1, OLIG2 and POU5F1. The sample-permutation footprint test does not guard against shared hub targets.

The known answers above (JAK–STAT inhibited under ruxolitinib, ISGF3 in Calu-3) were set before this calibration in `evidence/real_data_run_2026-12-08/known_answers.json`. The degree-null method and its 5,000 relabelings were chosen after seeing that 1,000 lacked power at BH (Calu-3 lost ISGF3). That choice was made on real data, so it is not a held-out validation.

Unit tests: `python -B -m pytest -q real_data/test_real_data.py`: 27 passed. Full suite: 390 passed.
