# Standard workflow run, 2026-12-09

Command per study: `python -B real_data/standard_workflow.py --counts ... --samples ... --project ... --refs <pinned refs> --output <dir>` (exit 0 for all three).
Inputs: customer-format exports of GSE147507 (Series 1, 7, 16), GSE152418 and GSE91061, built from the SHA256-pinned GEO files; not committed.

- summary_cell.json: 4 cell-line contrasts, 3 vs 3. 20 relabelings, so the permutation check cannot reach significance; GSEA is reported alone and labeled as a ranking.
- summary_pbmc.json: COVID-19 vs healthy PBMC (~sex). 23 of 26 Hallmark and 301 of 301 GO BP GSEA sets confirmed by the permutation test.
- summary_mel.json: melanoma nivolumab, 3 contrasts. No set confirmed: PR/CR on vs pre has 9 pairs (512 exact relabelings), PD on vs pre has 13 or more pairs. GSEA alone had 13 to 29 Hallmark sets at q<0.05 per contrast; these are not reported as findings.
- null_pbmc_healthy.json: 5 random 8 vs 9 splits of 17 healthy PBMC samples (seed 2026). gseapy alone: 12.8 Hallmark and 13.2 GO BP sets per split at q<0.05 (all false). Permutation test and combined call: 0.

Unit tests: `python -B -m pytest -q real_data/test_real_data.py` 21 passed.
