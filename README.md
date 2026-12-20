# PARPiresist_StructBiomarker — dedup_v1 corrected frozen release

- **Release:** dedup_v1_20261220b (corrected)
- **Date:** 2026-12-20
- **GitHub:** https://github.com/tjogzt/PARPiresist_StructBiomarker
- **Zenodo (concept DOI, resolves to the latest version):** https://doi.org/10.5281/zenodo.25445493
- **License:** MIT (see LICENSE)

This repository is the corrected frozen code-and-processed-data release accompanying the manuscript
"Coverage limited stability and domain context in BRCA missense variant classification"
by Qingqing Mo, Pingbo Chen, Cheng Xu, Ya Wang, Ting Hu, Qian Sun, and Tao Zhu (corresponding author).

This corrected release supersedes the earlier dedup_v1_20261220 archive for submission purposes; the earlier archive is retained on Zenodo under the same concept DOI. It is the analysis snapshot for the submission. Earlier pre-dedup artifacts based on 644 BRCA1/2 and 986 pan-gene variants, and a seven-feature primary model, are superseded and are not the current analysis basis.

## Funding

This work was supported by the National Natural Science Foundation of China (Grant Nos. 82403759 to C.X., 82403616 to Y.W., and 82403469 to Q.S.).

## Frozen analysis design

- **Analysis unit:** unique protein variant (Gene + AA_Change); ClinVar record deduplication kept the record with the highest Review_score, then the smallest numeric ClinVar ID, then earliest row.
- **Cohorts:** BRCA1/2 630 unique variants (241 pathogenic/likely pathogenic, 389 benign/likely benign; BRCA1 333, BRCA2 297); pan-gene 797 (630 BRCA + 167 non-BRCA from 8 genes; ATM 99; 334 pathogenic, 463 benign); AlphaMissense-matched 621 (621 of 630 matched; 9 unmatched); VUS 5,238 unique variants from 10,708 ClinVar records.
- **Primary model:** six features (BLOSUM62, Grantham, combined score, domain importance, in-functional-domain, PPI interface); Review_score excluded from the primary model and reported only in a seven-feature sensitivity model.
- **Validation:** 30 repeated position-grouped stratified 5-fold CV seeds (49 and 1–29); fixed 100 boosting rounds, no early stopping, max_depth 4, eta 0.05, subsample 0.8, colsample_bytree 0.8.
- **VUS primary model:** BRCA-only six-feature model trained on the 630 unique variants; three sensitivity models are also reported (BRCA-only seven-feature, pan-gene six-feature, pan-gene seven-feature).
- **Thresholds:** predicted likely pathogenic when probability > 0.5; high-confidence when > 0.80 or < 0.20.
- **All estimates are internal cross-validation or model-based predictions; there is no independent external validation.**

## Headline results at freeze

| Analysis | N | AUC (mean ± SD) | Sensitivity | Specificity |
|---|---:|---:|---:|---:|
| BRCA1/2 six-feature (primary) | 630 | 0.870 ± 0.006 | 0.678 | 0.900 |
| BRCA1/2 seven-feature (sensitivity) | 630 | 0.879 ± 0.007 | 0.717 | 0.900 |
| ATM only six-feature | 99 | 0.771 ± 0.031 | 0.793 | 0.535 |
| Pooled non-BRCA (8 genes) six-feature | 167 | 0.724 ± 0.021 | 0.684 | 0.616 |
| All 10 genes six-feature | 797 | 0.819 ± 0.005 | 0.609 | 0.864 |

Other frozen findings: AlphaMissense matched-621 AUC 0.956 versus 0.874 ± 0.006 for the six-feature model; primary VUS model predicted 607/5,238 (11.6%) likely pathogenic and 3,259/5,238 (62.2%) high-confidence; FoldX 167-subset AUC 0.830 (95% bootstrap CI 0.761–0.890); adding FoldX to the six-feature subset model increased AUC from 0.605 ± 0.045 to 0.745 ± 0.025 (exploratory, only 23 benign variants); GDSC2 is reported as Supplementary Note 1 / Supplementary Figure S2.

## What is here

- code/ — analysis code, including the dedup_v1 freeze, repeated-CV rerun, pan-gene subgroups, ablation, VUS 2×2 models, FoldX subset CI/incremental analysis and Figure 4 scripts. Some older scripts are retained as historical context; RUN_ORDER.md identifies the current pipeline.
- data/processed/ — processed input and frozen analysis data. dedup_v1/ contains the frozen 630/797 tables, ClinVar ID mapping, FoldX subset and frozen manifest.
- results/dedup_v1_rerun/ — all dedup_v1 result files, including per-fold CV metrics, VUS predictions, ablation, FoldX CI/incremental and figure source data.
- results/ — selected upstream FoldX/GDSC result files needed for reproducibility.
- submission_preparation/my_manuscript/ — final canonical manuscript source and exports, final Table 1–2 and Supplementary Tables S1–S19, final Figures 1–4 and Supplementary Figures S1–S2, and Supplementary Notes; author metadata, CRediT contributions and conflict-of-interest statement.
- submission_preparation/cover_letter.pdf / .tex — final cover letter.
- RUN_ORDER.md, SOFTWARE_ENVIRONMENT.md, DATA_DICTIONARY.md, DATA_PROVENANCE.md, SEEDS_AND_HYPERPARAMETERS.md — reproduction details.

## Not redistributed

- Raw ClinVar TSV (419 MB), raw GDSC/TCGA/COSMIC files: public sources; snapshot identifiers and a SHA-256 for the raw ClinVar file are recorded in DATA_PROVENANCE.md.
- FoldX 5.1 binaries: not redistributed. Calling scripts and output tables are included.

## Citation

If you use this release: Mo, Q., Chen, P., Xu, C., Wang, Y., Hu, T., Sun, Q., & Zhu, T. (2026). PARPiresist_StructBiomarker dedup_v1 (corrected): code and processed data for six-feature BRCA missense variant classification [Data set]. Zenodo. https://doi.org/10.5281/zenodo.25445493

## Contact

Tao Zhu, Tongji Hospital, Tongji Medical College, Huazhong University of Science and Technology; ORCID 0009-0001-0779-2245; email zhutao@tjh.tjmu.edu.cn.
