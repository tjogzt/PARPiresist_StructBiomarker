# Run order — dedup_v1 frozen analysis

Run all commands from the repository root. The analysis environment is recorded in SOFTWARE_ENVIRONMENT.md. The frozen results in results/dedup_v1_rerun/ and tables in submission_preparation/my_manuscript/tables_final/ are the outputs of this sequence.

The upstream feature tables (data/processed/features_scored.csv and data/processed/features_pangene_v2.csv) and the raw-source extraction are frozen inputs; the raw downloads are not redistributed. The freeze begins with unique-variant deduplication.

1. Freeze the 630 BRCA and 797 pan-gene unique-variant cohorts and ClinVar-ID maps

    python3 code/dedup_v1_freeze.py

   Outputs: data/processed/dedup_v1/features_brca_dedup_v1.csv, features_pangene_dedup_v1.csv, clinvar_id_map_brca_v1.csv, clinvar_id_map_pangene_v1.csv, frozen_manifest_v1.json.

2. Repeated position-grouped 5-fold CV: BRCA630, pan-gene797 and AlphaMissense-matched621; six and seven features; 30 seeds (49 and 1–29)

    Rscript code/dedup_v1_rerun_cv.R

   Outputs: results/dedup_v1_rerun/cv_per_fold_all.csv, cv_summary_all.csv, alphamissense_matched621.csv, paired_diff_*.csv.

3. ATM-only (n=99), pooled non-BRCA (n=167) and all-10-gene (n=797) breakdown plus all-797 six-feature importance

    Rscript code/dedup_v1_pangene_subgroups.R

   Outputs: pangene_breakdown_summary.csv, pangene_breakdown_per_fold.csv, pangene_breakdown_seed_means.csv, pangene797_six_feature_importance.csv.

4. Feature-group ablation on BRCA630 (30 seeds)

    Rscript code/ablation_dedup630.R

   Outputs: ablation_630.csv.

5. VUS 2×2 predictions (5,238 unique VUS; BRCA-only six = primary; three sensitivity models)

    Rscript code/vus_2x2_dedup.R

   Outputs: vus_predictions_4models_v1.csv. The three obsolete pre-dedup model columns are retained in that working file only; the cleaned primary-plus-sensitivity table is vus_predictions_4models_v1_clean.csv and the submission table is Supplementary Table S12.

6. Build and analyse the 167-variant FoldX subset (FoldX 5.1 outputs already frozen; FoldX is not redistributed)

    python3 code/build_foldx_subset_167_v1.py
    Rscript code/foldx_subset_ci_incremental_v1.R

   Outputs: data/processed/dedup_v1/foldx_subset_167_v1.csv; foldx_subset_ci.csv, foldx_subset_auc.csv, foldx_subset_auc_diff_bootstrap.csv, foldx_incremental_cv_per_fold.csv, foldx_incremental_cv_seed_means.csv, foldx_incremental_paired.csv, foldx_incremental_summary.csv.

7. Figure 4 source data and plot

    Rscript code/dedup_v1_figure4_v1.R
    Rscript code/dedup_v1_figure4_plot_v1.R

   Outputs: brca630_six_oof_seed49.csv, brca630_six_feature_importance.csv, brca630_six_seed_auc.csv; submission_preparation/my_manuscript/figures_final/Figure4_ML_model.pdf.

8. Main Table 2 and document exports

    python3 code/build_table2_final_v1.py
    python3 submission_preparation/rebuild_submission_exports.py
    cd submission_preparation && pdflatex -interaction=nonstopmode -halt-on-error cover_letter.tex

   Outputs: Table2_ML_performance.csv; manuscript.tex/docx/pdf; SUPPLEMENTARY_NOTES_v01.pdf/docx; Tables_Main_PDF.pdf; Tables_Main_Word.docx; Tables_Supplementary_Word.docx; cover_letter.pdf.

9. Supplementary figure S2 (GDSC2) and Figure 3

    Rscript code/fig5_gdsc2.R
    Rscript code/fig3_stability_foldx.R

   GDSC2 was moved out of the main Results after the dedup_v1 freeze; its narrative is in SUPPLEMENTARY_NOTES_v01.md and the caption is Supplementary Figure S2.

Notes
- Pipeline entry points are numbered above; do not use older scripts whose names include the superseded 644/986 or seven-feature-primary analyses.
- code/fig4_ml_model_dedup630.R is retained only as a superseded historical attempt; the final Figure 4 uses dedup_v1_figure4_plot_v1.R with actual seed-49 out-of-fold predictions.
- The 30 seeds are c(49, 1:29). The bootstrap seed is 20261220; seed 49 is also used for the OOF ROC display, full-data feature importance and VUS model fits. See SEEDS_AND_HYPERPARAMETERS.md.

## v1.1.0 additions (PARP-ENHANCE-004/005 and submission packaging)

10. External validation and calibration (ENHANCE-004)

    python3 code/enhance_004_sge_features.py
    Rscript code/enhance_004_predict_external.R
    python3 code/enhance_004_external_metrics.py
    python3 code/enhance_004_current_clinvar_features.py
    python3 code/enhance_004_clinvar_metrics.py
    Rscript code/enhance_004_oof_predictions.R
    python3 code/enhance_004_calibration_thresholds.py
    python3 code/enhance_004_subgroups.py
    python3 code/enhance_004_comparators_fetch.py
    python3 code/enhance_004_comparators_metrics.py
    python3 code/enhance_004_missingness_circularity.py
    python3 code/enhance_004_vus_orthogonal.py
    python3 code/enhance_004_figures.py
    python3 code/enhance_004_submission_tables.py

11. SGE comparator context, FoldX-on-SGE and domain stratification (ENHANCE-005)

    python3 code/enhance_005_sge_comparators_fetch.py
    python3 code/enhance_005_sge_comparators_metrics.py
    python3 code/enhance_005_sge_foldx_domains.py
    python3 code/enhance_005_submission_tables.py

12. v1.1.0 submission exports

    python3 submission_preparation/rebuild_submission_exports.py
    cd submission_preparation && pdflatex -interaction=nonstopmode -halt-on-error cover_letter.tex
    cd .. && python3 code/build_additional_file_1.py

   Outputs: Human Genomics manuscript (MANUSCRIPT_FULL_LENGTH.md/.tex/.docx/.pdf), cover_letter.pdf, Additional_file_1.pdf, Additional_file_2..5 CSVs.
