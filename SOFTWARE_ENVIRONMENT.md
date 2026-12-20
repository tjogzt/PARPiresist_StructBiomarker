# Software environment (captured 2026-12-20)

- Operating system: macOS 27.2.1 (Darwin arm64).
- R 4.5.0 (2025-04-11).
- R packages used: xgboost 1.7.6.1, pROC 1.19.1, PRROC 1.4, ggplot2 4.0.3, patchwork 1.3.2, dplyr 1.2.0, caret 7.0.1, scales, gridExtra, cowplot.
- Python 3.12.7; pandas 2.3.3; NumPy 2.2.6; SciPy 1.13.1; scikit-learn 1.6.1.
- Document conversion: pandoc 3.7.0.2; XeTeX 3.141592653-2.6-0.999998 (TeX Live 2026); pdfTeX 3.141592653-2.6-1.40.29 (TeX Live 2026).
- Main manuscript PDF: Times New Roman (xelatex); supplementary Word tables: python-docx, landscape.

A full R sessionInfo() dump is in environment_R_sessionInfo_dedup_v1.txt. The analysis report and audit notes live in the parent project only; this public release contains code, processed data, final tables/figures and manuscript exports.

Core xgboost settings (all analyses): objective binary:logistic; eval_metric auc; max_depth 4; eta 0.05; subsample 0.8; colsample_bytree 0.8; nthread 2; nrounds 100; no early stopping and no test-fold model selection.
