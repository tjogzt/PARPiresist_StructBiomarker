# Tables Index (updated 2026-12-20, dedup_v1 freeze)

Main tables:

| Label | File | Content |
|---|---|---|
| Table 1 | `Table1_stability_combined.csv` | FoldX 5.1 BuildModel ΔΔG (kcal/mol) for the 11 structurally mappable variants in the 172 cohort; columns Gene, Domain, HGVS, Position, FoldX ddG (kcal/mol), ClinVar Classification, PDB. Matches `results/foldx_buildmodel_172_results.csv`. |
| Table 2 | `Table2_ML_performance.csv` | Repeated position-grouped 5-fold CV (30 seeds; mean ± SD of seed-level means) for the BRCA1/2 630-variant six-feature primary model, seven-feature sensitivity model, and the 99-variant ATM-only, 167-variant pooled non-BRCA and 797-variant all-10-gene six/seven-feature models. AUC_2.5–97.5% is the 2.5th–97.5th percentile of seed-level mean AUC. |

Supplementary tables (S1–S34; continuous, no gap):

| Label | File | Content |
|---|---|---|
| S1 | `Supplementary_Table_S1_variant_list.csv` | 172-variant initial analytical cohort list. |
| S2 | `Supplementary_Table_S2_features_630.csv` | 630 unique-variant feature matrix (all features, ClinVar ID, label). |
| S3 | `Supplementary_Table_S3_AlphaMissense_benchmark.csv` | AlphaMissense (matched 621): AUC 0.956, sensitivity 0.862, specificity 0.974; matched XGBoost six-feature (AUC 0.874 ± 0.006) and seven-feature sensitivity. |
| S4 | `Supplementary_Table_S4_VUS_prediction_summary.csv` | 5,238 unique VUS: primary BRCA-only six-feature counts and the three sensitivity models, by gene (likely pathogenic, likely benign, high-confidence, total). |
| S5 | `Supplementary_Table_S5_GDSC2_olaparib.csv` | GDSC2 cohort composition: 542 cell lines, 8 truncating, 0 missense, 534 WT; 4 truncating and 143 WT with usable IC50 (finite ≤100 μM). |
| S6 | `Supplementary_Table_S6_pan_gene_summary.csv` | 8-row repeated-CV (30 seeds) performance for BRCA1/2, ATM-only (n=99), pooled non-BRCA (n=167) and all 10 genes (n=797), six and seven features. |
| S7 | `Supplementary_Table_S7_gene_panel.csv` | 10-gene HRD panel (BRCA1/2 plus 8 non-BRCA genes), counts and class breakdown. |
| S8 | `Supplementary_Table_S8_domain_details.csv` | Domain definitions, boundaries, functions, importance and variant counts in the 630 cohort. |
| S9 | `Supplementary_Table_S9_ClinVar_ID_mapping.csv` | ClinVar ID mapping/deduplication audit for BRCA630 and PanGene797: kept/merged IDs, review scores, label/feature conflicts. |
| S10 | `Supplementary_Table_S10_VUS_model_comparison.csv` | Unified VUS 2×2 counts and agreement vs primary: 4 models (training set × six/seven features); 607–1,217 likely pathogenic; 3,259–1,427 high-confidence; Spearman/Pearson, class agreement and mean absolute difference. |
| S11 | `Supplementary_Table_S11_FoldX_BuildModel_ordered.csv` | 169 ordered-region FoldX BuildModel candidates (167 ok, 2 failed), annotated with AA_Change, ClinVar ID/class, domain, Review_score and failure note. |
| S12 | `Supplementary_Table_S12_VUS_predictions_5238.csv` | Per-variant VUS predictions for all 5,238: primary columns (BRCA-only six-feature) plus the three sensitivity-model probabilities/classes and annotation fields. |
| S13 | `Supplementary_Table_S13_feature_ablation_630.csv` | Feature-group ablation on BRCA630 (30 seeds): six-feature full, leave-one-feature-out, sequence-only and domain-only models. |
| S14 | `Supplementary_Table_S14_repeated_CV_per_fold.csv` | Per-fold metrics for 30 seeds × 6 models (BRCA630, pan-gene797, AlphaMissense-matched621; six/seven). |
| S15 | `Supplementary_Table_S15_repeated_CV_summary.csv` | Seed-level summary (mean, SD, 2.5–97.5th percentiles) for the same 6 models and 8 metrics. |
| S16 | `Supplementary_Table_S16_FoldX_subset_CI.csv` | FoldX 167-subset AUC: 95% bootstrap and DeLong CI; paired-bootstrap AUC differences vs BLOSUM62 and Grantham. |
| S17 | `Supplementary_Table_S17_FoldX_incremental_seed_means.csv` | FoldX incremental model: per-seed mean AUC, sensitivity and specificity for six features vs six+FoldX on the 167 subset (30 seeds). |
| S18 | `Supplementary_Table_S18_FoldX_incremental_summary.csv` | FoldX incremental comparison summary: mean paired AUC difference, SD, range and number of positive seeds. |
| S19 | `Supplementary_Table_S19_AlphaMissense_matched621.csv` | Per-variant AlphaMissense scores/classes for the 621 unique matched variants. |
| S20 | `Supplementary_Table_S20_SGE_external_validation.csv` | BRCA1 SGE external validation: primary non-overlap and sensitivity analyses (n, class counts, AUC/CI, PR-AUC, sensitivity, specificity, Brier). |
| S21 | `Supplementary_Table_S21_SGE_variant_predictions.csv` | Per-variant SGE features, functional classes and six-feature model predictions (n=1,837; CSV-only large table). |
| S22 | `Supplementary_Table_S22_new_ClinVar_predictions.csv` | Newly classified ClinVar BRCA1/2 variants after 2026-05-15 absent from 630 (n=69): annotations and model predictions. |
| S23 | `Supplementary_Table_S23_calibration_bins.csv` | Calibration reliability bins (10 equal-frequency bins) from seed-mean OOF probabilities. |
| S24 | `Supplementary_Table_S24_threshold_utility.csv` | Fixed-threshold utility table (p>0.50, p>0.80, p<0.20). |
| S25 | `Supplementary_Table_S25_subgroups.csv` | Subgroup performance: gene, domain and FoldX computability subsets. |
| S26 | `Supplementary_Table_S26_comparator_panel.csv` | REVEL, BayesDel, ClinPred and EVE coverage, matched-subset AUC and paired AUC differences. |
| S27 | `Supplementary_Table_S27_FoldX_missingness.csv` | FoldX computability by label, domain and annotated-region proxy. |
| S28 | `Supplementary_Table_S28_VUS_SGE_overlap.csv` | Orthogonal check of VUS primary classes against BRCA1 SGE functional classes. |
| S29 | `Supplementary_Table_S29_VUS_new_ClinVar_overlap.csv` | Orthogonal check of VUS against post-snapshot ClinVar reclassifications. |
| S30 | `Supplementary_Table_S30_SGE_comparator_panel.csv` | SGE primary-set comparator context: AlphaMissense, REVEL, BayesDel, ClinPred coverage/AUC with CI and paired AUC differences vs six-feature model; EVE unavailable. |
| S31 | `Supplementary_Table_S31_FoldX_SGE_validation_metrics.csv` | FoldX ΔΔG discrimination of SGE FUNC vs LOF (n=154; all training-overlap). |
| S32 | `Supplementary_Table_S32_FoldX_SGE_variant_predictions.csv` | Per-variant FoldX SGE analysis set (n=154; CSV-only). |
| S33 | `Supplementary_Table_S33_SGE_domain_performance.csv` | SGE domain-stratified six-feature model performance (RING/BRCT/Other): n, AUC, FPR, specificity. |
| S34 | `Supplementary_Table_S34_SGE_variant_comparator_scores.csv` | Per-variant primary SGE comparator scores (AlphaMissense official, REVEL, BayesDel, ClinPred; n=1,508; CSV-only). |

## Notes
- `archive_legacy_tables/` and `backup_old_tables/` are historical and MUST NOT be submitted/used.
- Old S9 PPI table is archived (unsourced predicted interface areas) and is not part of the submission. S9 now contains the deduplication/ClinVar ID map. The earlier S10 VUS sensitivity file (correlations only) was merged into the unified S10 and its old copy archived.
- `TABLE_INDEX.md` is superseded by this file (kept only as history).
- All CSV tables were regenerated/validated after the dedup_v1 freeze. `Tables_Main_PDF.pdf`/`Tables_Main_Word.docx` and `Tables_Supplementary_Word.docx` are rebuilt by `submission_preparation/rebuild_submission_exports.py`; Supplementary Table S12 is supplied as a CSV because of its size.
- Figure 5 is no longer a main figure: GDSC2 is Supplementary Figure S2 and is reported in `SUPPLEMENTARY_NOTES_v01.md` (Supplementary Note 1).

- S20–S29 and Figures S3–S4 were added 2026-12-20 under PARP-ENHANCE-004; S21 is CSV-only alongside S12.

- S30–S34 added 2026-12-20 under PARP-ENHANCE-005 (SGE comparator context, FoldX-on-SGE, SGE domain stratification); S32 and S34 are CSV-only large tables.
