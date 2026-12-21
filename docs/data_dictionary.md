# Data dictionary (B1 core)

## Inputs (relative to `paths.data_dir`)

| File | Rows × cols | Key columns / meaning |
|---|---|---|
| `external/clinvar.tsv.gz` | 8,980,556 records (gzip TSV) | raw ClinVar snapshot (access 2026-05-24); columns indexed in `config.clinvar.raw_columns` |
| `processed/clinvar_missense_highconf.csv` | 644 × 15 | frozen BRCA high-confidence cohort; keys Gene, AA_Change, ClinVar_ID |
| `external/initial_cohort/cleaned_missense_variants.csv` | 172 × 12 | initial structural cohort DDG_Precise/Original_Class/Domain |
| `external/initial_cohort/mutations_input.csv` | 222 × 5 | corrected mutation list; 172 non-synonymous unique after filter |
| `processed/AlphaMissense_BRCA1_BRCA2.tsv.gz` | 35,227 lines (comments + header + 35,226 records) | AlphaMissense BRCA1/2 TSV; P38398/P51587 used |
| `processed/foldx_buildmodel_ordered_results.csv` | 169 × 7 | FoldX BuildModel outputs; 167 ok / 2 no_average_rc255 |
| `processed/foldx_buildmodel_172_results.csv` | 11 × 7 | initial cohort FoldX BuildModel outputs |
| `raw/drug_response/GDSC2_updated.rds` | external RDS | complete file required; local snapshot truncated (see provenance) |

## Core intermediate tables

| File | Rows × cols | Key fields |
|---|---|---|
| `features_172_variants.csv` | 172 × 10 | Gene, Mutation, Position, Domain, DDG_Precise, Original_Class, DDG_category, Domain_importance, In_functional_domain, outcome |
| `features_integrated.csv` | 644 × 17 | adds Domain/PPI/Review_score/DDG/Label/ClinVar_ID inputs |
| `features_scored.csv` | 644 × 20 | adds BLOSUM62, Grantham, Combined_score (`-BLOSUM62 + Grantham/200`) |
| `features_pangene_v2.csv` | 986 × 12 | 644 canonical BRCA rows + 342 non-BRCA rows |
| `features_with_am.csv` | 633 × 19 | features + am_score, am_class; 621 unique protein variants |
| `brca_vus_with_features.csv` | 10,708 × 18 | VUS feature table; legacy VUS PPI profile |
| `dedup_v1/features_brca_dedup_v1.csv` | 630 × 20 | unique BRCA protein variants (241 pathogenic, 389 benign) |
| `dedup_v1/features_pangene_dedup_v1.csv` | 797 × 13 | unique pan-gene variants |
| `dedup_v1/clinvar_id_map_brca_v1.csv` | 630 × 11 | merged/kept ClinVar IDs and conflict audit |
| `dedup_v1/clinvar_id_map_pangene_v1.csv` | 797 × 11 | same for pan-gene |
| `dedup_v1/foldx_subset_167_v1.csv` | 167 × 18 | FoldX subset (144 pathogenic, 23 benign) |
| `foldx_fair_merged.csv` | 167 × 14 | FoldX subset with renamed feature columns for subgroup/missingness analyses |
| `dedup_v1_rerun/cv_per_fold_all.csv` | 900 × 12 | 6 models × 30 seeds × 5 folds |
| `dedup_v1_rerun/cv_summary_all.csv` | 6 × 33 | mean/SD/quantile metrics per model |
| `dedup_v1_rerun/alphamissense_matched621.csv` | 1 × 8 | official AlphaMissense AUC/PR-AUC/sens/spec on matched 621 |
| `dedup_v1_rerun/pangene_breakdown_summary.csv` | 8 × 18 | Table 2 source rows |
| `dedup_v1_rerun/ablation_630.csv` | 10 × 6 | feature-group ablation |
| `dedup_v1_rerun/vus_unique_input.csv` | 5,238 × 18 | unique VUS feature table |
| `dedup_v1_rerun/vus_predictions_4models_v1_clean.csv` | 5,238 × 26 | four-model clean VUS predictions |
| `results/tables/table_s12_vus_predictions.csv` | 5,238 × 26 | canonical S12 table |

## Output conventions

- Model positive class: pathogenic/likely pathogenic = 1; benign/likely benign = 0.
- Probability thresholds: 0.50 classification; high confidence if >0.80 or <0.20 (config `thresholds`).
- `Pred_Class_*` labels: `Likely_Pathogenic` if probability > 0.50 else `Likely_Benign`.
- CV: 30 seeds [49, 1–29]; position-grouped stratified 5-fold; group label rounded mean; no early stopping.
- R and Python scripts write English-only logs; no local absolute paths in repository code.
