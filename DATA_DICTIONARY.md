# Data dictionary — dedup_v1 frozen release

All files are CSV unless noted. Row unit is a protein variant (Gene + AA_Change) for feature tables; one row per predicted VUS for VUS tables; one row per fold per seed for CV tables.

## Core variant fields

| Field | Definition |
|---|---|
| Gene | BRCA1, BRCA2 or one of the eight non-BRCA HRD genes (ATM, CHEK2, PALB2, BRIP1, RAD51C, RAD51D, BARD1, RAD51). |
| Position | Protein residue number in the translation used by the ClinVar HGVS annotation. |
| Ref_AA, Alt_AA | Reference and alternate amino acid (three-letter codes). |
| AA_Change | Normalized protein change, e.g. p.Ala938Pro. Gene + AA_Change is the deduplication key. |
| ref1, alt1 | One-letter reference/alternate amino acids in the FoldX subset table. |
| Label | 1 = pathogenic or likely pathogenic; 0 = benign or likely benign. Pathogenic is the positive class for sensitivity. |
| Label_name | ClinVar clinical class for the kept record (Pathogenic/Likely Pathogenic or Benign/Likely Benign). |
| ClinVar_ID | Numeric ClinVar VariationID of the kept record (ID, not AlleleID). |
| Review_score | ClinVar review confidence code: 4 = expert panel; 3 = multiple submitters/no conflicts; 1 = single submitter; 0 = no assertion criteria. |
| Review_status | Text ClinVar review-status description. |
| Domain | Domain label assigned in the manuscript (RING, BRCT1, BRCT2, Coiled-coil, BRC1–BRC8, DBD, Other). |
| Domain_importance | Ordinal 0–3 domain importance; see Supplementary Table S8 for assignments. |
| In_functional_domain | 1 if in a defined functional domain, 0 otherwise. |
| Is_PPI_interface | 1 if residue lies in an annotated protein–protein interface; zero-coded for non-BRCA genes because interface annotation was available only for BRCA1/2 (zero-coded does not mean no interface). |
| PPI_partner | Interface partner annotation where available; blank/NA otherwise. |
| DDG, DDG_source | Legacy initial-cohort stability values from the 172-variant phase; not used in the dedup_v1 primary models. |

## Model features

- BLOSUM62: substitution-matrix score. More negative = evolutionarily less favorable (direction reversed for AUC/effect-size reporting).
- Grantham: Grantham (1974) amino-acid distance (larger = more biochemically dissimilar).
- Combined_score = -BLOSUM62 + Grantham/200.
- Six-feature primary model: BLOSUM62, Grantham, Combined_score, Domain_importance, In_functional_domain, Is_PPI_interface.
- Seven-feature sensitivity model: the same six plus Review_score.
- Probability columns: Pred_Prob_* are model probabilities (0–1); Pred_Class_* are Likely_Pathogenic ($>0.5$) or Likely_Benign; high-confidence is $>0.80$ or $<0.20$.
- FoldX fields (foldx_subset_167_v1.csv and Supplementary Table S11): foldx_ddg = mean ΔΔG (kcal/mol) across five BuildModel runs (positive = destabilizing); foldx_sd = SD across runs; status = ok/no_average_rc255; status_note explains failures.

## Key files

| Path | Rows / contents |
|---|---|
| data/processed/dedup_v1/features_brca_dedup_v1.csv | 630 unique BRCA1/2 variants; 20 columns; frozen feature matrix. |
| data/processed/dedup_v1/features_pangene_dedup_v1.csv | 797 unique pan-gene variants; frozen feature matrix. |
| data/processed/dedup_v1/clinvar_id_map_brca_v1.csv | 630-row ClinVar ID mapping/dedup audit: n_records, kept_ClinVar_ID, merged_ClinVar_IDs, all_Review_scores, final_Review_score, label/review/feature conflict flags. |
| data/processed/dedup_v1/clinvar_id_map_pangene_v1.csv | Same 797-row mapping for the pan-gene cohort. |
| data/processed/dedup_v1/foldx_subset_167_v1.csv | 167 successful FoldX variants with annotations and labels. |
| data/processed/dedup_v1/frozen_manifest_v1.json | Input/output SHA-256 manifest, rule, counts (644→630; 986→797). |
| results/dedup_v1_rerun/cv_per_fold_all.csv | 900 rows (6 models × 30 seeds × 5 folds); columns fold, auc, pr_auc, sensitivity, specificity, balanced_acc, brier, accuracy, seed, pooled_auc, pooled_pr_auc, model. |
| results/dedup_v1_rerun/cv_summary_all.csv | Seed-level summary for 6 models: mean, SD and 2.5th/97.5th percentiles of AUC, PR-AUC, sensitivity, specificity, balanced accuracy, Brier and accuracy, plus pooled-AUC summary. |
| results/dedup_v1_rerun/pangene_breakdown_summary.csv | 8-row cohort breakdown (BRCA630, ATM99, pooled non-BRCA167, all797; six and seven features). |
| results/dedup_v1_rerun/ablation_630.csv | 10 ablation models with AUC mean, SD, and 2.5th/97.5th percentiles. |
| results/dedup_v1_rerun/vus_predictions_4models_v1_clean.csv | 5,238 unique VUS with the four current model probabilities/classes (BRCA-only six primary; other three sensitivity). |
| results/dedup_v1_rerun/brca630_six_oof_seed49.csv | 630 rows: seed-49 out-of-fold probability and fold for figure 4a. |
| results/dedup_v1_rerun/brca630_six_feature_importance.csv | Six-feature gain/cover/frequency and Gain_pct. |
| results/dedup_v1_rerun/foldx_subset_ci.csv, foldx_subset_auc.csv, foldx_subset_auc_diff_bootstrap.csv | FoldX 167-subset AUC CIs and paired-bootstrap contrasts. |
| results/dedup_v1_rerun/foldx_incremental_*.csv | 30-seed six vs six+FoldX comparison on the 167 subset. |
| submission_preparation/my_manuscript/tables_final/ | Final Table 1, Table 2 and Supplementary Tables S1–S19; see TABLE_FINAL_INDEX.md for row counts and definitions. |
| submission_preparation/my_manuscript/figures_final/ | Final Figures 1–4 and Supplementary Figures S1–S2. |

## Important coding notes

- Review_score was excluded from the primary six-feature model; use only the six-feature probability columns for the primary VUS result.
- Old columns Pred_Prob, Pred_Prob_BRCA_only and Pred_Prob_no_Review_score were from pre-dedup analyses and are not included in the clean file or in the submission tables.
- High-confidence class counts in Supplementary Table S4 count high-confidence variants overall by gene (including total likely pathogenic/benign); Supplementary Table S10 gives the high-confidence split into pathogenic/benign and the 2×2 comparison.
- Supplementary Table S9 combines both cohorts; the same BRCA variant appears in both cohort sections because the pan-gene cohort includes the BRCA630 variants.
- FoldX is not redistributed; see FoldX 5.1 output tables and calling scripts.
