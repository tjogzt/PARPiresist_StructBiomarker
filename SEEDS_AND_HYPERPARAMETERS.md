# Seeds, folds and hyperparameters — dedup_v1

## Repeated cross-validation

- Design: position-grouped stratified 5-fold CV, as defined in the manuscript Methods.
- Seeds: 30 seeds exactly: c(49, 1, 2, ..., 29). seed 49 is also the representative seed.
- For each seed: set.seed(seed); positions (Gene:Position) are grouped; each position group is labelled by round(mean(Label)); within each label stratum, groups are randomly permuted and assigned by rep(1:5, length.out = n).
- All variants at the same position stay in one fold. All model comparisons (six vs seven features) use the identical seed-specific folds.
- For each seed, the five fold metrics are averaged; reported mean and SD are across the 30 seed-level means. AUC_lo/AUC_hi are 2.5th/97.5th percentiles of the 30 seed-level means, not confidence intervals.
- PCA/feature selection: none. Fixed hyperparameters for every model: max_depth 4, eta 0.05, subsample 0.8, colsample_bytree 0.8, nthread 2, 100 boosting rounds, objective binary:logistic, eval_metric auc; no early stopping; no test-fold model selection.
- Seed 49: used for the OOF ROC display (Figure 4a), full-data six-feature model importance (Figure 4c), and VUS model fits. The seed-49 OOF pooled AUC is 0.864; mean repeated-CV AUC is 0.870 ± 0.006.

## Bootstrap and paired comparisons

- FoldX subset AUC CI: DeLong and 10,000 stratified bootstrap resamples (seed 20261220), sampling cases and controls separately within the 167-variant subset.
- AUC difference vs BLOSUM62/Grantham: paired bootstrap, 10,000 resamples, same resampled variant indices for both AUCs.
- FoldX incremental models: same 30 CV seeds as the main analysis; six features vs six + foldx_ddg on the 167-variant subset; paired by seed.

## Other deterministic definitions

- Label: 1 = pathogenic or likely pathogenic; 0 = benign or likely benign; pathogenic is the positive class for sensitivity.
- VUS classify: likely pathogenic if probability > 0.5; high-confidence if > 0.80 or < 0.20.
- Primary VUS model: BRCA-only six-feature model trained on all 630 unique BRCA1/2 variants.
- Dedup: unique protein variant = Gene + AA_Change; keep highest Review_score; tie-break smallest numeric ClinVar ID, then earliest row.
- FoldX subset: 167 successful BuildModel results (144 pathogenic, 23 benign) among 169 candidates; BuildModel results averaged over five runs.
- All genes: BRCA1, BRCA2, ATM, CHEK2, PALB2, BRIP1, RAD51C, RAD51D, BARD1, RAD51.
