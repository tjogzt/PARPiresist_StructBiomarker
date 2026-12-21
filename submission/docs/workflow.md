# Workflow and topology (v1.2.0; B1+B2 implemented)

All 41 scripts are topologically ordered. Script `01_common_utilities.py` is the shared helper; core pipeline stages are `02`–`18`; external validation, comparators, figures, tables and validation are `19`–`41`. Every input is produced by a lower-numbered script or is a declared frozen external input (`config/config.yaml`; bundled inputs in `data/frozen/`, source/license/disposition in `docs/input_manifest.md`). All scripts accept `--config` and resolve paths from the submission root.

## B1 — core pipeline (scripts 02–18; shared helper is 01)

| Step | Script | Main inputs | Main outputs |
|---:|---|---|---|
| 02 | `02_download_clinvar.py` | cached raw ClinVar or pinned official URL; frozen inputs | `input_checksums.json`; download completeness/gzip/SHA check; drift warning → exit non-zero |
| 03 | `03_build_cohorts.py` | raw ClinVar; frozen mutations_input/cleaned table; frozen BRCA highconf | 8 non-BRCA highconf tables; `features_172_variants.csv` |
| 04 | `04_build_brca_features.py` | frozen BRCA highconf; frozen cleaned DDG table; features_172 | `features_integrated.csv` |
| 05 | `05_score_sequence_features.py` | features_integrated | `features_scored.csv` |
| 06 | `06_build_vus_features.py` | raw ClinVar; unified training PPI boundaries | `brca_vus_with_features.csv` (10,708) |
| 07 | `07_build_pangene_features.py` | features_scored; non-BRCA cohorts | `features_pangene_v2.csv` (986) |
| 08 | `08_match_alphamissense.py` | features_scored; frozen AlphaMissense TSV | `features_with_am.csv` (633/621) |
| 09 | `09_run_foldx_buildmodel.py` | features_scored; features_172; user FoldX engine | optional regenerated BuildModel results; `--dry-run` mapping only |
| 10 | `10_prepare_gdsc2.R` | complete GDSC2 RDS (optional; local copy truncated) | `gdsc2_brca_ic50.csv` if RDS supplied; S2 uses frozen truth table otherwise |
| 11 | `11_freeze_dedup_cohorts.py` | features_scored; features_pangene_v2; ClinVar ID maps | dedup 630/797; ID maps; frozen manifest |
| 12 | `12_build_foldx_subset.py` | dedup BRCA; frozen/regenerated FoldX results | `foldx_subset_167_v1.csv`; `foldx_fair_merged.csv` |
| 13 | `13_analyze_foldx_subset.R` | FoldX 167 subset | FoldX CI/AUC/incremental CV outputs |
| 14 | `14_run_primary_cv.R` | dedup 630/797; features_with_am | `cv_per_fold_all.csv`, `cv_summary_all.csv`, AM 621, paired diffs |
| 15 | `15_run_pangene_subgroups.R` | dedup features; CV outputs | pan-gene breakdown; 797 importance |
| 16 | `16_run_feature_ablation.R` | dedup BRCA | `ablation_630.csv` |
| 17 | `17_prepare_vus_table.py` | VUS features | `vus_unique_input.csv` (5,238) |
| 18 | `18_predict_vus.R` | dedup features; vus_unique_input | clean four-model VUS predictions; B1 `table_s12_vus_predictions.csv` |

## B2 — external validation, comparators, figures, tables and validation (scripts 19–41)

| Step | Script | Main inputs | Main outputs |
|---:|---|---|---|
| 19 | `19_build_sge_features.py` | frozen Findlay xlsx; dedup 630 | `enhance_004/sge_variants_features.csv` (1,837 unique proteins) |
| 20 | `20_build_new_clinvar_features.py` | frozen temporal ClinVar compact slice; dedup 630 | `enhance_004/clinvar_new_variants_features.csv` (69) |
| 21 | `21_predict_external.R` | dedup 630; SGE/new-ClinVar features | `sge_predictions.csv`; `clinvar_new_predictions.csv` |
| 22 | `22_validate_external.py` | external predictions | `sge_metrics_summary.csv`; `clinvar_new_metrics.csv` |
| 23 | `23_generate_oof_predictions.R` | dedup 630 | `oof_predictions_per_seed.csv`; `oof_seed_mean_predictions.csv` |
| 24 | `24_calibrate_thresholds.py` | OOF predictions | `calibration_bins.csv`, `calibration_summary.csv`, `threshold_table.csv` |
| 25 | `25_subgroup_analysis.py` | OOF predictions; dedup; foldx_fair_merged | subgroup gene/domain/FoldX files; AUC differences |
| 26 | `26_foldx_missingness.py` | dedup; foldx_fair_merged; VUS clean | FoldX missingness by label/domain/region; review-score distribution |
| 27 | `27_fetch_comparators.py` | live MyVariant.info API; frozen BRCA highconf; Findlay xlsx | comparator raw/SGE record/protein score tables; network failures non-zero; no cache fallback |
| 28 | `28_comparator_metrics.py` | comparator fetch outputs; OOF; SGE predictions; AlphaMissense TSV | BRCA630/SGE comparator coverage, AUC, paired differences, EVE missing note |
| 29 | `29_vus_orthogonal_checks.py` | VUS clean; SGE/ClinVar new predictions | VUS–SGE and VUS–ClinVar overlap tables |
| 30 | `30_sge_foldx_domain_analysis.py` | SGE predictions; FoldX fair merged; dedup | SGE domain performance; SGE FoldX subset/metrics |
| 31 | `31_make_figure4_sources.R` | dedup 630; CV outputs | seed-49 OOF, feature importance, seed AUC sources |
| 32 | `32_plot_figure4.R` | Figure 4 sources; CV; ablation | `Figure4_ML_model.pdf`; dynamic annotation JSON |
| 33 | `33_make_table2.py` | pan-gene breakdown | `Table2_ML_performance.csv` |
| 34 | `34_plot_figure3.R` | frozen FoldX 172 results; features_172; FoldX CI | `Figure3_stability.pdf`; annotation JSON |
| 35 | `35_plot_supplementary_figure2.R` | frozen GDSC truth table (or regenerated 09 output) | `Supplementary_Fig2_GDSC2_olaparib.pdf`; annotation JSON |
| 36 | `36_plot_figure1.py` | features_172 | `Figure1_overview.pdf`; annotation JSON |
| 37 | `37_plot_figure2.R` | config domains (BRCA1/2) | `Figure2_domain_architecture.pdf` (domain-only panels A/B); annotation JSON |
| 38 | `38_plot_supplementary_figure1.py` | config QC-flow counts; features_172 | `Supplementary_Fig1.pdf`; annotation JSON |
| 39 | `39_plot_supplementary_figures_s3_s4.py` | calibration bins/summary; external predictions | `Supplementary_Fig3_calibration_reliability.pdf`; `Supplementary_Fig4_external_validation.pdf`; annotation JSONs |
| 40 | `40_export_result_tables.py` | B1/B2 results; frozen FoldX/AlphaMissense/GDSC inputs | `Table2` + Supplementary Tables S1–S34 under `results/tables/` |
| 41 | `41_validate_canonical_numbers.py` | B1/B2 results, table outputs, figure annotation JSONs | PASS/FAIL ledger (B1 canonical incl. unified VUS 795/4,443/3,176, B2 external, figure annotations, table row counts) |

## Renumbering applied in the submission copy (2026-12-22)

The baseline `github_release_v1.2.0/` uses `scripts/common.py` plus scripts `01`–`40`. In the separate `submission/` copy the shared helper is now `01_common_utilities.py` and every original numbered script moved by +1 (`old 01 -> new 02`, …, `old 40 -> new 41`). The table above already uses the new names and numbers. The original published release tree and its historical mapping remain unchanged in `github_release_v1.2.0/docs/workflow.md`.
