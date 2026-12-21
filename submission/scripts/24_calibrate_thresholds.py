#!/usr/bin/env python3
"""Calibration intercept/slope, 10-bin ECE and fixed-threshold utility from 30-seed mean OOF probabilities.

Author: Research Team (refactor)
Created: 2026-12-20
Inputs: results/intermediate/enhance_004/oof_seed_mean_predictions.csv; oof_predictions_per_seed.csv.
Outputs: results/intermediate/enhance_004/{calibration_bins,calibration_summary,threshold_table}.csv.
Usage: python3 scripts/24_calibrate_thresholds.py --config config/config.yaml
"""
import argparse
import numpy as np, pandas as pd, statsmodels.api as sm
from sklearn.metrics import roc_auc_score, brier_score_loss, average_precision_score
from scipy.stats import norm
import importlib

_common = importlib.import_module("01_common_utilities")
load_config = _common.load_config
add_config_argument = _common.add_config_argument
output_path = _common.output_path


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    add_config_argument(ap)
    args = ap.parse_args()
    cfg = load_config(args.config)
    # Resolve operating thresholds and confidence limits from config.yaml; no numeric cut-offs are embedded below.
    thr = float(cfg["thresholds"]["prediction"])
    hi_thr = float(cfg["thresholds"]["high_conf_positive"])
    lo_thr = float(cfg["thresholds"]["high_conf_negative"])
    ci = float(cfg["bootstrap"]["ci"])
    out = output_path(cfg, "enhance_004/calibration_bins.csv").parent
    m = pd.read_csv(out / "oof_seed_mean_predictions.csv")
    per = pd.read_csv(out / "oof_predictions_per_seed.csv")
    au = []
    for s, g in per.groupby("seed"):
        au.append(np.mean([roc_auc_score(h.Label, h.pred_prob) for _, h in g.groupby("fold")]))
    au = np.array(au)
    y = m.Label.values.astype(int)
    p = m.seed_mean_prob.values.astype(float)
    eps = 1e-6
    pclip = np.clip(p, eps, 1 - eps)
    lp = np.log(pclip / (1 - pclip))
    fit = sm.Logit(y, sm.add_constant(lp)).fit(disp=0)
    intercept = float(fit.params.iloc[0]) if hasattr(fit.params, "iloc") else float(fit.params[0])
    slope = float(fit.params.iloc[1]) if hasattr(fit.params, "iloc") else float(fit.params[1])
    bins = pd.qcut(p, q=int(cfg["calibration"]["n_bins"]), labels=False, duplicates="drop")
    rows = []
    for b in sorted(pd.unique(bins)):
        idx = bins == b
        n = int(idx.sum())
        om = float(p[idx].mean())
        obs = float(y[idx].mean())
        z = float(norm.ppf(1.0 - (1.0 - ci) / 2.0))
        denom = 1 + z * z / n
        centre = (obs + z * z / (2 * n)) / denom
        half = z * np.sqrt(obs * (1 - obs) / n + z * z / (4 * n * n)) / denom
        rows.append(
            dict(
                bin=int(b) + 1,
                n=n,
                mean_pred=om,
                observed_fraction=obs,
                ci_low=max(0, centre - half),
                ci_high=min(1, centre + half),
            )
        )
    cb = pd.DataFrame(rows)
    cb["abs_calibration_gap"] = (cb.observed_fraction - cb.mean_pred).abs()
    cb["weight"] = cb.n / len(m)
    ece = float((cb.weight * cb.abs_calibration_gap).sum())
    cb.to_csv(out / "calibration_bins.csv", index=False)
    summary = pd.DataFrame(
        [
            dict(
                n=len(m),
                n_pathogenic=int((y == 1).sum()),
                n_benign=int((y == 0).sum()),
                auc=roc_auc_score(y, p),
                pr_auc=average_precision_score(y, p),
                brier=brier_score_loss(y, p),
                calibration_intercept=intercept,
                calibration_slope=slope,
                ece_equal_frequency_10bin=ece,
                n_bins=len(cb),
                per_seed_auc_mean=au.mean(),
                per_seed_auc_sd=au.std(ddof=1),
                n_seeds=len(au),
            )
        ]
    )
    summary.to_csv(out / "calibration_summary.csv", index=False)

    def roc_metrics(y, predpos):
        predpos = predpos.astype(bool)
        TP = int(((predpos) & (y == 1)).sum())
        FP = int(((predpos) & (y == 0)).sum())
        TN = int(((~predpos) & (y == 0)).sum())
        FN = int(((~predpos) & (y == 1)).sum())
        sens = TP / (TP + FN) if TP + FN else np.nan
        spec = TN / (TN + FP) if TN + FP else np.nan
        ppv = TP / (TP + FP) if TP + FP else np.nan
        npv = TN / (TN + FN) if TN + FN else np.nan
        return TP, FP, TN, FN, sens, spec, ppv, npv

    th = []
    r = roc_metrics(y, (p > thr))
    th.append(
        dict(
            rule=f"p>{thr:.2f} = likely pathogenic",
            positive_class="pathogenic",
            TP=r[0],
            FP=r[1],
            TN=r[2],
            FN=r[3],
            sensitivity=r[4],
            specificity=r[5],
            ppv=r[6],
            npv=r[7],
            calls=int((p > thr).sum()),
        )
    )
    r = roc_metrics(y, (p > hi_thr))
    th.append(
        dict(
            rule=f"p>{hi_thr:.2f} = high-confidence pathogenic",
            positive_class="pathogenic",
            TP=r[0],
            FP=r[1],
            TN=r[2],
            FN=r[3],
            sensitivity=r[4],
            specificity=r[5],
            ppv=r[6],
            npv=r[7],
            calls=int((p > hi_thr).sum()),
        )
    )
    yb = 1 - y
    pb = p < lo_thr
    TP = int((pb & (yb == 1)).sum())
    FP = int((pb & (yb == 0)).sum())
    TN = int(((~pb) & (yb == 0)).sum())
    FN = int(((~pb) & (yb == 1)).sum())
    sens = TP / (TP + FN)
    spec = TN / (TN + FP)
    ppv = TP / (TP + FP) if TP + FP else np.nan
    npv = TN / (TN + FN) if TN + FN else np.nan
    th.append(
        dict(
            rule=f"p<{lo_thr:.2f} = high-confidence benign",
            positive_class="benign",
            TP=TP,
            FP=FP,
            TN=TN,
            FN=FN,
            sensitivity=sens,
            specificity=spec,
            ppv=ppv,
            npv=npv,
            calls=int(pb.sum()),
        )
    )
    pd.DataFrame(th).to_csv(out / "threshold_table.csv", index=False)
    print(summary.round(4).to_string(index=False))
    print(pd.DataFrame(th).round(4).to_string(index=False))


if __name__ == "__main__":
    main()
