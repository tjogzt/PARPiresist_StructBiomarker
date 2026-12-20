# Figure Index (updated 2026-12-20, dedup_v1)

Manuscript figure labels and the files that implement them. Only these six files are cited in `MANUSCRIPT_FULL_LENGTH.md`; main figures are Figure 1–4, and GDSC2 is now Supplementary Figure S2.

| Manuscript label | File | Content |
|---|---|---|
| Figure 1 | `Figure1_overview.pdf` | (A) pathogenicity class counts (46 pathogenic, 54 likely pathogenic, 72 benign/likely benign); (B) gene distribution (BRCA1 54, BRCA2 118); (C) domain counts (BRCT 6, RING 4, BRC 39, DBD 20, Other 103). Rebuilt 2026-12-19. |
| Figure 2 | `Figure2_oncoprint.pdf` | (A) top 20 recurrent variants; (B) BRCA1 domain structure; (C) BRCA2 domain structure |
| Figure 3 | `Figure3_stability.pdf` | FoldX 5.1 BuildModel ΔΔG for the 11 structurally mappable variants in the 172 cohort (rebuilt 2026-12-19; `code/fig3_stability_foldx.R`). Legend now reports the 630-cohort FoldX subset and its 95% bootstrap CI. |
| Figure 4 | `Figure4_ML_model.pdf` | Revised 2026-12-20 from `code/dedup_v1_figure4_plot_v1.R`: (a) seed-49 out-of-fold ROC for the six-feature 630-variant primary model (pooled AUC 0.864; repeated-CV mean AUC 0.870 ± 0.006); (b) seed-level mean AUC distribution across 30 repeated CV seeds for six-feature primary and seven-feature sensitivity; (c) gain-based six-feature importance; (d) feature-group ablation AUC (mean and 2.5–97.5th seed quantiles). Panel source data are in `results/dedup_v1_rerun/brca630_six_oof_seed49.csv`, `brca630_six_seed_auc.csv`, `brca630_six_feature_importance.csv`, `cv_per_fold_all.csv` and `ablation_630.csv`. |
| Supplementary Figure S1 | `Supplementary_Fig1.pdf` | QC flow: 234 compiled → −44 synonymous (190) → −18 duplicate/non-unique → 172 analytical cohort |
| Supplementary Figure S2 | `Supplementary_Fig2_GDSC2_olaparib.pdf` | GDSC2 olaparib IC50: 4 BRCA-truncating vs 143 wild-type cell lines with usable IC50 (≤100 μM definition; 8 truncating / 534 WT overall). Demoted from main Figure 5 to Supplementary Fig. S2 on 2026-12-20; its Methods and Results are in `SUPPLEMENTARY_NOTES_v01.md` (Supplementary Note 1). |

## Files in this directory that are NOT part of the submission
These are legacy/unrelated and are not cited by the manuscript (exclude from the submission package):
`Fig1A_workflow.pdf`, `clinical_precise_energy.pdf`, `immune_hrd_analysis.pdf`, `kaplan_meier_brca.pdf`, `multi_drug_sensitivity.pdf`, `structural_main_findings.pdf`, `survival_curves_extension.pdf`, `tcga_icgc_comparison.pdf`, `Figure5_GDSC2_olaparib.pdf` (old main-figure copy; now superseded by `Supplementary_Fig2_GDSC2_olaparib.pdf`), and `archive_unused/`.

## Notes
- Figure 1 and Supplementary Figure S1 were rebuilt on 2026-12-19 because the previous PDFs showed old HRD/sequencing-coverage content.
- Figure 3 was regenerated on 2026-12-19 with real FoldX 5.1 BuildModel values.
- The earlier `code/fig4_ml_model_dedup630.R` attempted to draw a 'mean ROC' from aggregate metrics and produced an invalid single-point ROC; it is superseded by `code/dedup_v1_figure4_plot_v1.R`, which uses actual out-of-fold predictions for panel a.
- `Supplementary_Fig2_GDSC2_olaparib.pdf` was regenerated on 2026-12-20 with the unified usable-IC50 threshold of ≤100 μM (WT n=143).
