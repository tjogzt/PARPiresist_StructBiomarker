# PARPiresist_StructBiomarker — v1.1.0 release

- **Release:** v1.1.0 (2026-12-20); supersedes dedup_v1_20261220b and the earlier dedup_v1_20261220 archive
- **GitHub:** https://github.com/tjogzt/PARPiresist_StructBiomarker
- **Zenodo (concept DOI, resolves to latest version):** https://doi.org/10.5281/zenodo.25445493
- **Zenodo (this v1.1.0 version DOI):** https://doi.org/10.5281/zenodo.25451728
- **License:** MIT (see LICENSE)

This repository is the code, processed-data and manuscript-source release accompanying the manuscript
"Coverage limited stability and domain context in BRCA missense variant classification"
by Qingqing Mo, Pingbo Chen, Cheng Xu, Ya Wang, Ting Hu, Qian Sun, and Tao Zhu (corresponding author), prepared for submission as a Research article to *Human Genomics*.

**v1.1.0 status.** This release extends dedup_v1_20261220b with PARP-ENHANCE-004 and PARP-ENHANCE-005: external validation in BRCA1 saturation genome editing (SGE) and newly classified ClinVar variants; calibration and threshold utility; subgroup and FoldX-availability performance; REVEL/BayesDel/ClinPred comparator panel; SGE comparator context; FoldX-on-SGE functional discrimination; SGE domain-stratified performance; FoldX missingness/review-score analyses; and VUS orthogonal checks. It also contains the Human Genomics revised manuscript, structured abstract, BMC-order Declarations, cover letter, single Additional file 1 PDF, and the four large machine-readable CSV tables (Additional files 2–5). Earlier archives remain on Zenodo under the same concept DOI.

Earlier pre-dedup artifacts based on 644 BRCA1/2 and 986 pan-gene variants, and a seven-feature primary model, are superseded and are not the current analysis basis.

## Funding

This work was supported by the National Natural Science Foundation of China (Grant Nos. 82403759 to C.X., 82403616 to Y.W., and 82403469 to Q.S.).

## Analysis design (v1.1.0)

- **Analysis unit:** unique protein variant (Gene + AA_Change); ClinVar record deduplication kept the record with the highest Review_score, then the smallest numeric ClinVar ID, then earliest row.
- **Cohorts:** BRCA1/2 630 unique variants (241 pathogenic/likely pathogenic, 389 benign/likely benign; BRCA1 333, BRCA2 297); pan-gene 797 (630 BRCA + 167 non-BRCA from 8 genes; ATM 99; 334 pathogenic, 463 benign); AlphaMissense-matched 621 (621 of 630 matched; 9 unmatched); VUS 5,238 unique variants from 10,708 ClinVar records; time-independent ClinVar validation 69 newly classified variants; BRCA1 SGE primary non-overlap set 1,508 variants (1,255 functional, 253 loss-of-function).
- **Primary model:** six features (BLOSUM62, Grantham, combined score, domain importance, in-functional-domain, PPI interface); Review_score excluded from the primary model and reported only in a seven-feature sensitivity model.
- **Validation:** 30 repeated position-grouped stratified 5-fold CV seeds (49 and 1–29); fixed 100 boosting rounds, no early stopping, max_depth 4, eta 0.05, subsample 0.8, colsample_bytree 0.8. Bootstrap seed 20261220.
- **VUS primary model:** BRCA-only six-feature model trained on the 630 unique variants; three sensitivity models are also reported (BRCA-only seven-feature, pan-gene six-feature, pan-gene seven-feature).
- **Thresholds:** predicted likely pathogenic when probability > 0.5; high-confidence when > 0.80 or < 0.20; no tuning on external data.
- **External validation:** frozen model applied without retraining to (i) primary non-overlap SGE FUNC/LOF set and (ii) 69 newly classified ClinVar variants absent from the 630 set. SGE comparator context: AlphaMissense, REVEL, BayesDel (add_af), ClinPred; EVE unavailable from MyVariant.info/dbNSFP and reported as a limitation.
- **FoldX-on-SGE:** FoldX ΔΔG from the 167 BuildModel results mapped to SGE variants with FUNC/LOF labels (n=154; all training-overlap; explicitly not independent validation).

## Headline results (v1.1.0)

| Analysis | N | AUC (mean ± SD) | Sensitivity | Specificity |
|---|---:|---:|---:|---:|
| BRCA1/2 six-feature (primary) | 630 | 0.870 ± 0.006 | 0.678 | 0.900 |
| BRCA1/2 seven-feature (sensitivity) | 630 | 0.879 ± 0.007 | 0.717 | 0.900 |
| ATM only six-feature | 99 | 0.771 ± 0.031 | 0.793 | 0.535 |
| Pooled non-BRCA (8 genes) six-feature | 167 | 0.724 ± 0.021 | 0.684 | 0.616 |
| All 10 genes six-feature | 797 | 0.819 ± 0.005 | 0.609 | 0.864 |

Primary-model estimates in this table are internal cross-validation results. External validation and failure-map findings:

- **SGE primary non-overlap (n=1,508):** six-feature model AUC 0.626 (95% CI 0.589–0.665), sensitivity 0.708, specificity 0.430 at 0.5; overlap-included sensitivity AUC 0.659.
- **SGE comparator context (same set):** AlphaMissense AUC 0.892 (n=1,507), REVEL 0.847 (n=1,507), BayesDel 0.866 (n=1,508), ClinPred 0.833 (n=1,508); six-feature model 0.625–0.628 on matched sets. EVE unavailable.
- **SGE domain-stratified six-feature performance:** RING AUC 0.845 (FPR 0.725), BRCT AUC 0.648 (FPR 0.847), Other AUC 0.655 (FPR 0.000, sensitivity 0.000).
- **FoldX ΔΔG on SGE LOF vs FUNC:** AUC 0.851 (95% CI 0.778–0.910; n=154, 16 FUNC/138 LOF; all training-overlap).
- **Time-independent ClinVar (n=69; 48 P/LP, 21 B/LB):** AUC 0.829 (95% CI 0.719–0.926), sensitivity 0.604, specificity 0.810.
- **Calibration (seed-mean OOF, n=630):** intercept 0.025, slope 1.040, ECE 0.057, Brier 0.133; threshold and calibration estimates are likely optimistic (no independent calibration set).
- **Subgroups:** BRCA1 AUC 0.896 (n=333), BRCA2 0.824 (n=297); BRCT1 0.495 (n=53; specificity 0); FoldX-computable subset 0.640 (n=167) vs non-computable 0.825 (n=463; difference −0.184, 95% CI −0.313 to −0.058).
- **Comparators (ClinVar matched sets):** REVEL 0.919 (n=621), BayesDel 0.974 (n=624), ClinPred 0.985 (n=624); six-feature model 0.877/0.874/0.874. BayesDel and ClinPred were trained on ClinVar-derived data, so these two comparisons may include training-set overlap.
- **VUS orthogonal checks:** predicted likely-pathogenic VUS with SGE calls: LOF 35/173 (20.2%) vs likely-benign 17/122 (13.9%); 2/69 newly classified ClinVar variants overlapped the VUS set (both concordant).
- **AlphaMissense matched-621 AUC 0.956** versus 0.874 ± 0.006 for the six-feature model; primary VUS model predicted 607/5,238 (11.6%) likely pathogenic and 3,259/5,238 (62.2%) high-confidence.
- **GDSC2:** no BRCA missense variants with olaparib response data; reported as Additional file 1: Note 1, Fig. S2 and Table S5, not a validation analysis.

## What is here

- `code/` — analysis code, including the dedup_v1 freeze, repeated-CV rerun, pan-gene subgroups, ablation, VUS 2×2 models, FoldX subset CI/incremental analysis, Figure 4 scripts, all `enhance_004_*` and `enhance_005_*` scripts, and `build_additional_file_1.py`. Some older scripts are retained as historical context; RUN_ORDER.md identifies the current pipeline and the v1.1.0 additions.
- `data/processed/` — processed input and frozen analysis data. `dedup_v1/` contains the frozen 630/797 tables, ClinVar ID mapping, FoldX subset and frozen manifest.
- `results/dedup_v1_rerun/`, `results/enhance_004/`, `results/enhance_005/` — result files: per-fold CV metrics, VUS predictions, ablation, FoldX CI/incremental, external validation, calibration, subgroups, comparators, missingness, VUS orthogonal checks and figure source data.
- `results/` — selected upstream FoldX/GDSC result files needed for reproducibility.
- `submission_preparation/my_manuscript/` — final canonical Human Genomics manuscript source and exports (`MANUSCRIPT_FULL_LENGTH.md`, `.tex`, `.docx`, `.pdf`), final Table 1–2 and Supplementary Tables S1–S34, final Figures 1–4 and Additional file 1 Figures S1–S4, Supplementary Notes 1–3, author metadata, CRediT contributions and conflict-of-interest statement.
- `submission_preparation/cover_letter.pdf` / `.tex` — final Human Genomics cover letter.
- `submission_preparation/Additional_file_1.pdf` — single Additional file 1 PDF (title/S-number mapping, Notes 1–3, Figs S1–S4, Tables S1–S34).
- `submission_preparation/Additional_file_2_Table_S12_VUS_predictions.csv`, `Additional_file_3_Table_S21_SGE_variant_predictions.csv`, `Additional_file_4_Table_S32_FoldX_SGE_variant_predictions.csv`, `Additional_file_5_Table_S34_SGE_variant_comparator_scores.csv` — large machine-readable tables S12, S21, S32, S34.
- RUN_ORDER.md, SOFTWARE_ENVIRONMENT.md, DATA_DICTIONARY.md, DATA_PROVENANCE.md, SEEDS_AND_HYPERPARAMETERS.md — reproduction details.

## Not redistributed

- Raw ClinVar TSV (419 MB), raw GDSC/TCGA/COSMIC files and the raw Findlay 2018 SGE workbook: public sources; snapshot identifiers and checksums are recorded in DATA_PROVENANCE.md and the analysis scripts/results.
- FoldX 5.1 binaries: not redistributed. Calling scripts and output tables are included.

## Citation

If you use this release: Mo, Q., Chen, P., Xu, C., Wang, Y., Hu, T., Sun, Q., & Zhu, T. (2026). PARPiresist_StructBiomarker (v1.1.0): code, processed data and manuscript sources for coverage-limited stability and domain-context BRCA missense variant classification [Data set]. Zenodo. https://doi.org/10.5281/zenodo.25451728

Concept DOI (latest version): https://doi.org/10.5281/zenodo.25445493

## Contact

Tao Zhu, Tongji Hospital, Tongji Medical College, Huazhong University of Science and Technology; ORCID 0009-0001-0779-2245; email zhutao@tjh.tjmu.edu.cn.
