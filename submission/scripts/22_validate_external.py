#!/usr/bin/env python3
"""Compute external SGE and temporal ClinVar validation metrics with bootstrap 95% CIs (2000 draws, seed 20261220).

Author: Research Team (refactor)
Created: 2026-12-20
Inputs: results/intermediate/enhance_004/{sge_predictions,clinvar_new_predictions}.csv.
Outputs: results/intermediate/enhance_004/{sge_metrics_summary,clinvar_new_metrics}.csv.
Usage: python3 scripts/22_validate_external.py --config config/config.yaml
"""
import argparse
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score, average_precision_score, brier_score_loss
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
    ci = float(cfg["bootstrap"]["ci"])
    pct_lo = 100.0 * (1.0 - ci) / 2.0
    pct_hi = 100.0 - pct_lo
    out = output_path(cfg, "enhance_004/sge_metrics_summary.csv").parent
    d = pd.read_csv(out / "sge_predictions.csv")
    print("total SGE unique", len(d), "in630", int(d.in_630.sum()))
    sets = {
        "primary_nonoverlap_source": d[
            (~d.in_630) & (d.func_class_source.isin(["FUNC", "LOF"]))
        ].copy(),
        "sensitivity_overlap_included_source": d[d.func_class_source.isin(["FUNC", "LOF"])].copy(),
        "sensitivity_nonoverlap_resolved": d[
            (~d.in_630) & (d.func_class_resolved.isin(["FUNC", "LOF"]))
        ].copy(),
        "sensitivity_overlap_resolved": d[d.func_class_resolved.isin(["FUNC", "LOF"])].copy(),
    }
    rng = np.random.default_rng(int(cfg["sge"]["bootstrap_seed"]))
    nboot = int(cfg["bootstrap"]["n"])

    def auc_ci(y, p):
        y = np.asarray(y)
        p = np.asarray(p)
        n = len(y)
        vals = []
        for _ in range(nboot):
            idx = rng.integers(0, n, n)
            yy = y[idx]
            if len(np.unique(yy)) < 2:
                continue
            vals.append(roc_auc_score(yy, p[idx]))
        return np.percentile(vals, [pct_lo, pct_hi])

    rows = []
    for name, x in sets.items():
        cls = "func_class_source" if "source" in name else "func_class_resolved"
        x = x.copy()
        x["y"] = (x[cls] == "LOF").astype(int)
        y = x.y.values
        p = x.pred_prob.values
        pred = (p > thr).astype(int)
        TP = int(((pred == 1) & (y == 1)).sum())
        FN = int(((pred == 0) & (y == 1)).sum())
        TN = int(((pred == 0) & (y == 0)).sum())
        FP = int(((pred == 1) & (y == 0)).sum())
        auc = roc_auc_score(y, p)
        pr = average_precision_score(y, p)
        brier = brier_score_loss(y, p)
        lo, hi = auc_ci(y, p)
        rows.append(
            dict(
                analysis=name,
                n=len(x),
                n_FUNC=int((y == 0).sum()),
                n_LOF=int((y == 1).sum()),
                n_INT=int((x[cls] == "INT").sum()),
                auc=auc,
                auc_lo=lo,
                auc_hi=hi,
                pr_auc=pr,
                sensitivity=TP / (TP + FN),
                specificity=TN / (TN + FP),
                brier=brier,
                TP=TP,
                FN=FN,
                TN=TN,
                FP=FP,
                predicted_gt05=int(pred.sum()),
                highconf_n=int(x.high_confidence.sum()),
            )
        )
    res = pd.DataFrame(rows)
    res.to_csv(out / "sge_metrics_summary.csv", index=False)
    print(res.round(4).to_string(index=False))
    # temporal ClinVar metrics (separate RNG stream reset to configured seed)
    d = pd.read_csv(out / "clinvar_new_predictions.csv")
    y = d.Label.values.astype(int)
    p = d.pred_prob.values.astype(float)
    pred = (p > thr).astype(int)
    TP = int(((pred == 1) & (y == 1)).sum())
    FN = int(((pred == 0) & (y == 1)).sum())
    TN = int(((pred == 0) & (y == 0)).sum())
    FP = int(((pred == 1) & (y == 0)).sum())
    rng = np.random.default_rng(int(cfg["sge"]["bootstrap_seed"]))
    vals = []
    for _ in range(nboot):
        idx = rng.integers(0, len(y), len(y))
        yy = y[idx]
        if len(np.unique(yy)) < 2:
            continue
        vals.append(roc_auc_score(yy, p[idx]))
    auc = roc_auc_score(y, p)
    lo, hi = np.percentile(vals, [pct_lo, pct_hi])
    res = pd.DataFrame(
        [
            dict(
                n=len(d),
                n_pathogenic=int((y == 1).sum()),
                n_benign=int((y == 0).sum()),
                auc=auc,
                auc_lo=lo,
                auc_hi=hi,
                pr_auc=average_precision_score(y, p),
                sensitivity=TP / (TP + FN),
                specificity=TN / (TN + FP),
                brier=brier_score_loss(y, p),
                TP=TP,
                FN=FN,
                TN=TN,
                FP=FP,
                predicted_gt05=int(pred.sum()),
                highconf_n=int(d.high_confidence.sum()),
                highconf_of_pathogenic=int(((d.high_confidence == 1) & (y == 1)).sum()),
                highconf_of_benign=int(((d.high_confidence == 1) & (y == 0)).sum()),
            )
        ]
    )
    res.to_csv(out / "clinvar_new_metrics.csv", index=False)
    print("\nTEMPORAL CLINVAR")
    print(res.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
