#!/usr/bin/env python3
"""Plot Supplementary Figures S3 (calibration reliability) and S4 (external validation ROC).

Author: Research Team (refactor)
Created: 2026-12-20
Inputs: results/intermediate/enhance_004/{calibration_bins,calibration_summary,sge_predictions,clinvar_new_predictions}.csv.
Outputs: results/figures/Supplementary_Fig3_calibration_reliability.pdf, Supplementary_Fig4_external_validation.pdf;
         results/intermediate/figure_annotations/{Supplementary_Fig3_calibration_reliability,Supplementary_Fig4_external_validation}.json.
Usage: python3 scripts/39_plot_supplementary_figures_s3_s4.py --config config/config.yaml
"""
import argparse, json
import numpy as np, pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.metrics import roc_curve, roc_auc_score
import importlib

_common = importlib.import_module("01_common_utilities")
load_config = _common.load_config
add_config_argument = _common.add_config_argument
output_path = _common.output_path
from pathlib import Path


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    add_config_argument(ap)
    args = ap.parse_args()
    cfg = load_config(args.config)
    OUT = output_path(cfg, "enhance_004/calibration_bins.csv").parent
    cb = pd.read_csv(OUT / "calibration_bins.csv")
    sm = pd.read_csv(OUT / "calibration_summary.csv").iloc[0]
    fig, ax = plt.subplots(figsize=(4.4, 4.2))
    yerr = [cb.observed_fraction - cb.ci_low, cb.ci_high - cb.observed_fraction]
    ax.errorbar(
        cb.mean_pred,
        cb.observed_fraction,
        yerr=yerr,
        fmt="o-",
        color="#1f4e79",
        capsize=3,
        label="Observed (95% Wilson CI)",
    )
    ax.plot([0, 1], [0, 1], "--", color="grey", label="Perfect calibration")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_xlabel("Mean predicted probability (seed-mean OOF)")
    ax.set_ylabel("Observed fraction pathogenic")
    ax.set_title("Calibration: six-feature model (630 variants)", fontsize=9)
    ax.text(
        0.04,
        0.96,
        f"Slope = {sm.calibration_slope:.2f}\nIntercept = {sm.calibration_intercept:.2f}\nECE = {sm.ece_equal_frequency_10bin:.3f}\nBrier = {sm.brier:.3f}",
        va="top",
        fontsize=7,
        transform=ax.transAxes,
    )
    ax.legend(fontsize=6, loc="lower right")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig_path3 = Path(cfg["paths"]["figures_dir"]) / "Supplementary_Fig3_calibration_reliability.pdf"
    fig_path3.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(fig_path3)
    plt.close(fig)
    ann3 = {
        "figure": "Supplementary_Fig3_calibration_reliability",
        "slope": float(sm.calibration_slope),
        "intercept": float(sm.calibration_intercept),
        "ece": float(sm.ece_equal_frequency_10bin),
        "brier": float(sm.brier),
        "n_bins": int(sm.n_bins),
    }
    output_path(
        cfg, "figure_annotations/Supplementary_Fig3_calibration_reliability.json"
    ).write_text(json.dumps(ann3, indent=2) + "\n")

    def roc_data(y, p):
        fpr, tpr, _ = roc_curve(y, p)
        return pd.DataFrame({"fpr": fpr, "tpr": tpr, "label": np.r_[1, np.zeros(len(fpr) - 1)]})

    sge = pd.read_csv(OUT / "sge_predictions.csv")
    s = sge[(~sge.in_630) & (sge.func_class_source.isin(["FUNC", "LOF"]))].copy()
    s["y"] = (s.func_class_source == "LOF").astype(int)
    cv = pd.read_csv(OUT / "clinvar_new_predictions.csv")
    r1 = roc_data(s.y.values, s.pred_prob.values)
    r1["panel"] = "SGE non-overlap (FUNC/LOF)"
    r1["auc"] = roc_auc_score(s.y, s.pred_prob)
    r2 = roc_data(cv.Label.values, cv.pred_prob.values)
    r2["panel"] = "New ClinVar after 2026-05-15 (not in 630)"
    r2["auc"] = roc_auc_score(cv.Label, cv.pred_prob)
    pd.concat([r1, r2]).to_csv(OUT / "FigS4_external_validation_source_data.csv", index=False)
    cb.to_csv(OUT / "FigS3_calibration_reliability_source_data.csv", index=False)
    fig, ax = plt.subplots(1, 2, figsize=(8.2, 3.7))
    for a, (rob, col, title) in zip(
        ax,
        [
            (r1, "#c0392b", f"SGE non-overlap (n={len(s)})"),
            (r2, "#2e6da4", f"New ClinVar after 2026-05-15 (n={len(cv)})"),
        ],
    ):
        a.plot(rob.fpr, rob.tpr, color=col, lw=1.8)
        a.plot([0, 1], [0, 1], "--", color="grey", lw=1)
        a.set_xlabel("1 - specificity")
        a.set_ylabel("Sensitivity")
        a.set_title(title, fontsize=9)
        a.text(
            0.95,
            0.06,
            f"AUC = {rob.auc.iloc[0]:.3f}",
            ha="right",
            fontsize=9,
            transform=a.transAxes,
        )
        a.spines[["top", "right"]].set_visible(False)
        a.set_xlim(0, 1)
        a.set_ylim(0, 1)
    fig.tight_layout()
    fig_path4 = Path(cfg["paths"]["figures_dir"]) / "Supplementary_Fig4_external_validation.pdf"
    fig.savefig(fig_path4)
    plt.close(fig)
    ann4 = {
        "figure": "Supplementary_Fig4_external_validation",
        "sge_n": int(len(s)),
        "sge_auc": float(roc_auc_score(s.y, s.pred_prob)),
        "clinvar_n": int(len(cv)),
        "clinvar_auc": float(roc_auc_score(cv.Label, cv.pred_prob)),
    }
    output_path(cfg, "figure_annotations/Supplementary_Fig4_external_validation.json").write_text(
        json.dumps(ann4, indent=2) + "\n"
    )
    print("wrote S3/S4", ann3, ann4)


if __name__ == "__main__":
    main()
