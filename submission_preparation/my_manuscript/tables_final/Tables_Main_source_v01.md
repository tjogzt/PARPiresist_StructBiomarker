# Main Tables

**Table 1. FoldX 5.1 BuildModel ΔΔG for the 11 structurally mappable variants in the 172-variant cohort.**

| Gene   | Domain   | HGVS     |   Position |   FoldX ddG (kcal/mol) | ClinVar Classification   | PDB   |
|:-------|:---------|:---------|-----------:|-----------------------:|:-------------------------|:------|
| BRCA1  | RING     | p.R7C    |          7 |                  0.62  | Likely Pathogenic        | 1JM7  |
| BRCA1  | RING     | p.E9Q    |          9 |                  0.27  | Likely Pathogenic        | 1JM7  |
| BRCA1  | RING     | p.L30F   |         30 |                  2.44  | Pathogenic               | 1JM7  |
| BRCA1  | RING     | p.Q60H   |         60 |                  0.58  | Pathogenic               | 1JM7  |
| BRCA1  | BRCT     | p.V1653E |       1653 |                  5.26  | Likely Pathogenic        | 1JNX  |
| BRCA1  | BRCT     | p.R1670T |       1670 |                  0.05  | Likely Pathogenic        | 1JNX  |
| BRCA1  | BRCT     | p.V1688L |       1688 |                  0.003 | Likely Pathogenic        | 1JNX  |
| BRCA1  | BRCT     | p.P1749S |       1749 |                  4.83  | Likely Pathogenic        | 1JNX  |
| BRCA1  | BRCT     | p.G1788V |       1788 |                 14.79  | Pathogenic               | 1JNX  |
| BRCA1  | BRCT     | p.L1800V |       1800 |                  0.47  | Benign                   | 1JNX  |
| BRCA2  | BRC      | p.K1541E |       1541 |                  1.02  | Pathogenic               | 1N0W  |

**Table 2. Repeated position-grouped 5-fold cross-validation (30 seeds) of the primary six-feature XGBoost model and sensitivity models.** AUC is the mean and AUC SD the standard deviation across 30 seed-level means (pathogenic positive); PR-AUC, sensitivity, specificity and Brier are means across seeds. Balanced accuracy and AUC 2.5th–97.5th percentiles are in Supplementary Table S6.

| Model                                   |   N |   AUC |   AUC SD |   PR-AUC |   Sensitivity |   Specificity |   Brier |
|:----------------------------------------|----:|------:|---------:|---------:|--------------:|--------------:|--------:|
| BRCA1/2 six-feature (primary)           | 630 | 0.87  |    0.006 |    0.829 |         0.678 |         0.9   |   0.136 |
| BRCA1/2 seven-feature (sensitivity)     | 630 | 0.879 |    0.007 |    0.841 |         0.717 |         0.9   |   0.13  |
| ATM only six-feature                    |  99 | 0.771 |    0.031 |    0.872 |         0.793 |         0.535 |   0.188 |
| ATM only seven-feature                  |  99 | 0.764 |    0.028 |    0.869 |         0.79  |         0.521 |   0.192 |
| Pooled non-BRCA (8 genes) six-feature   | 167 | 0.724 |    0.021 |    0.769 |         0.684 |         0.616 |   0.22  |
| Pooled non-BRCA (8 genes) seven-feature | 167 | 0.719 |    0.022 |    0.766 |         0.684 |         0.617 |   0.223 |
| All 10 genes six-feature                | 797 | 0.819 |    0.005 |    0.791 |         0.609 |         0.864 |   0.168 |
| All 10 genes seven-feature              | 797 | 0.834 |    0.005 |    0.804 |         0.648 |         0.856 |   0.161 |

