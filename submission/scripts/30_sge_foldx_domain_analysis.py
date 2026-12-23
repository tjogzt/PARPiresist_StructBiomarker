#!/usr/bin/env python3
"""SGE domain-stratified model performance and FoldX ddG discrimination of SGE FUNC vs LOF.

Author: Research Team (refactor)
Created: 2026-12-20
Inputs: results/intermediate/enhance_004/sge_predictions.csv; foldx_fair_merged.csv; dedup_v1/features_brca_dedup_v1.csv.
Outputs: results/intermediate/enhance_005/{sge_domain_model_performance,sge_foldx_subset,sge_foldx_subset_metrics}.csv.
Usage: python3 scripts/30_sge_foldx_domain_analysis.py --config config/config.yaml
"""
import argparse, re
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
import importlib

_common = importlib.import_module("01_common_utilities")
load_config = _common.load_config
add_config_argument = _common.add_config_argument
output_path = _common.output_path
AA3TO1 = _common.AA_3TO1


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
    OUT = output_path(cfg, "enhance_005/sge_domain_model_performance.csv").parent
    s = pd.read_csv(output_path(cfg, "enhance_004/sge_predictions.csv"))
    prim = s[(~s.in_630) & (s.func_class_source.isin(["FUNC", "LOF"]))].copy()
    prim["y"] = (prim.func_class_source == "LOF").astype(int)
    rng = np.random.default_rng(int(cfg["sge"]["bootstrap_seed"]))
    nboot = int(cfg["bootstrap"]["n"])

    def boot_auc(y, p):
        vals = []
        n = len(y)
        y = np.asarray(y)
        p = np.asarray(p)
        for _ in range(nboot):
            idx = rng.integers(0, n, n)
            yy = y[idx]
            if len(np.unique(yy)) < 2:
                continue
            vals.append(roc_auc_score(yy, p[idx]))
        return np.percentile(vals, [pct_lo, pct_hi]) if vals else (np.nan, np.nan)

    def domgrp(d):
        if d == "RING":
            return "RING"
        if d in ("BRCT1", "BRCT2"):
            return "BRCT"
        return "Other"

    prim["dom_grp"] = prim.Domain.map(domgrp)
    rows = []
    for g, x in prim.groupby("dom_grp"):
        y = x.y.values
        p = x.pred_prob.values
        pred = (p > thr).astype(int)
        FP = int(((pred == 1) & (y == 0)).sum())
        TN = int(((pred == 0) & (y == 0)).sum())
        TP = int(((pred == 1) & (y == 1)).sum())
        FN = int(((pred == 0) & (y == 1)).sum())
        auc = roc_auc_score(y, p) if len(np.unique(y)) == 2 else np.nan
        lo, hi = boot_auc(y, p) if len(np.unique(y)) == 2 else (np.nan, np.nan)
        rows.append(
            dict(
                domain_group=g,
                n=len(x),
                FUNC=int((y == 0).sum()),
                LOF=int((y == 1).sum()),
                AUC=auc,
                AUC_lo=lo,
                AUC_hi=hi,
                FPR=FP / (FP + TN) if FP + TN else np.nan,
                specificity=TN / (TN + FP) if TN + FP else np.nan,
                sensitivity=TP / (TP + FN) if TP + FN else np.nan,
            )
        )
    dom = pd.DataFrame(rows)
    dom.to_csv(OUT / "sge_domain_model_performance.csv", index=False)
    print(dom.round(4).to_string(index=False))
    fx = pd.read_csv(output_path(cfg, "foldx_fair_merged.csv"))
    d = pd.read_csv(output_path(cfg, "dedup_v1/features_brca_dedup_v1.csv"))

    def split(aa):
        mm = re.match(r"^p\.([A-Za-z]{3})(\d+)([A-Za-z]{3})$", str(aa))
        return mm.groups() if mm else (None, None, None)

    d["fx_key"] = [
        f"{r.Gene}|{r.Position}|{AA3TO1.get(split(r.AA_Change)[0], '?')}|{AA3TO1.get(split(r.AA_Change)[2], '?')}"
        for r in d.itertuples()
    ]
    fx["fx_key"] = (
        fx.Gene
        + "|"
        + fx.Position.astype(str)
        + "|"
        + fx.ref1.astype(str)
        + "|"
        + fx.alt1.astype(str)
    )
    m = fx.merge(d[["fx_key", "AA_Change"]], on="fx_key", how="left")
    sg = s.merge(m[["AA_Change", "foldx_ddg", "foldx_sd"]], on="AA_Change", how="inner")
    x = sg[sg.func_class_source.isin(["FUNC", "LOF"])].copy()
    x["y"] = (x.func_class_source == "LOF").astype(int)
    assert x.y.nunique() == 2
    auc = roc_auc_score(x.y, x.foldx_ddg)
    lo, hi = boot_auc(x.y.values, x.foldx_ddg.values)
    x.to_csv(OUT / "sge_foldx_subset.csv", index=False)
    pd.DataFrame(
        [
            dict(
                n=len(x),
                FUNC=int((x.y == 0).sum()),
                LOF=int((x.y == 1).sum()),
                in630=int(x.in_630.sum()),
                AUC=auc,
                AUC_lo=lo,
                AUC_hi=hi,
            )
        ]
    ).to_csv(OUT / "sge_foldx_subset_metrics.csv", index=False)
    print(
        "FoldX SGE metrics:",
        len(x),
        int((x.y == 0).sum()),
        int((x.y == 1).sum()),
        int(x.in_630.sum()),
        round(auc, 4),
        round(lo, 4),
        round(hi, 4),
    )


if __name__ == "__main__":
    main()
