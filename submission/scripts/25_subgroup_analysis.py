#!/usr/bin/env python3
"""Gene/domain/FoldX-availability subgroups using 30-seed mean OOF probabilities and bootstrap AUC differences.

Author: Research Team (refactor)
Created: 2026-12-20
Inputs: results/intermediate/enhance_004/oof_seed_mean_predictions.csv; dedup_v1/features_brca_dedup_v1.csv; foldx_fair_merged.csv.
Outputs: results/intermediate/enhance_004/{subgroup_gene,subgroup_domain,subgroup_foldx_availability,subgroup_auc_differences}.csv.
Usage: python3 scripts/25_subgroup_analysis.py --config config/config.yaml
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
    out = output_path(cfg, "enhance_004/subgroup_gene.csv").parent
    m = pd.read_csv(out / "oof_seed_mean_predictions.csv")
    d = pd.read_csv(output_path(cfg, "dedup_v1/features_brca_dedup_v1.csv"))
    fx = pd.read_csv(output_path(cfg, "foldx_fair_merged.csv"))
    fx["AA_Change"] = (
        fx["Gene"]
        + "|"
        + fx["Position"].astype(str)
        + "|"
        + fx["ref1"].astype(str)
        + "|"
        + fx["alt1"].astype(str)
    )

    def split(aa):
        mm = re.match(r"^p\.([A-Za-z]{3})(\d+)([A-Za-z]{3})$", str(aa))
        return mm.groups() if mm else (None, None, None)

    keys = []
    for r in d.itertuples():
        a, pos, b = split(r.AA_Change)
        keys.append(f"{r.Gene}|{r.Position}|{AA3TO1.get(a, '?')}|{AA3TO1.get(b, '?')}")
    d["fx_key"] = keys
    d["foldx_computable"] = d["fx_key"].isin(set(fx["AA_Change"])).astype(int)
    m = m.merge(
        d[["Gene", "Position", "AA_Change", "foldx_computable"]],
        on=["Gene", "Position", "AA_Change"],
        how="left",
    )
    assert m.foldx_computable.notna().all()
    m["foldx_computable"] = m.foldx_computable.astype(int)
    rng = np.random.default_rng(int(cfg["bootstrap"]["seed"]))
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

    def rowstats(x, name):
        y = x.Label.values.astype(int)
        p = x.seed_mean_prob.values.astype(float)
        pred = (p > thr).astype(int)
        TP = int(((pred == 1) & (y == 1)).sum())
        FN = int(((pred == 0) & (y == 1)).sum())
        TN = int(((pred == 0) & (y == 0)).sum())
        FP = int(((pred == 1) & (y == 0)).sum())
        outd = dict(
            group=name, n=len(x), n_pathogenic=int((y == 1).sum()), n_benign=int((y == 0).sum())
        )
        if len(np.unique(y)) == 2:
            outd["auc"] = roc_auc_score(y, p)
            lo, hi = boot_auc(y, p)
            outd["auc_lo"] = lo
            outd["auc_hi"] = hi
            outd["sensitivity"] = TP / (TP + FN)
            outd["specificity"] = TN / (TN + FP)
        else:
            outd.update(
                auc=np.nan, auc_lo=np.nan, auc_hi=np.nan, sensitivity=np.nan, specificity=np.nan
            )
        return outd

    gene = pd.DataFrame([rowstats(m[m.Gene == g], g) for g in ["BRCA1", "BRCA2"]])
    gene.to_csv(out / "subgroup_gene.csv", index=False)
    rows = []
    for g, x in m.groupby("Domain"):
        y = x.Label.values.astype(int)
        eligible = (
            len(x) >= int(cfg["subgroups"]["min_n"])
            and (y == 0).sum() >= int(cfg["subgroups"]["min_class_n"])
            and (y == 1).sum() >= int(cfg["subgroups"]["min_class_n"])
        )
        r = (
            rowstats(x, g)
            if eligible
            else dict(
                group=g,
                n=len(x),
                n_pathogenic=int((y == 1).sum()),
                n_benign=int((y == 0).sum()),
                auc=np.nan,
                auc_lo=np.nan,
                auc_hi=np.nan,
                sensitivity=np.nan,
                specificity=np.nan,
            )
        )
        r["auc_reported"] = bool(eligible)
        rows.append(r)
    dom = pd.DataFrame(rows).sort_values("n", ascending=False)
    dom.to_csv(out / "subgroup_domain.csv", index=False)
    fxg = pd.DataFrame(
        [
            rowstats(m[m.foldx_computable == 1], "FoldX computable"),
            rowstats(m[m.foldx_computable == 0], "FoldX not computable"),
        ]
    )
    fxg.to_csv(out / "subgroup_foldx_availability.csv", index=False)
    a = m[m.foldx_computable == 1]
    b = m[m.foldx_computable == 0]
    diffs = []
    for _ in range(nboot):
        ia = rng.integers(0, len(a), len(a))
        ib = rng.integers(0, len(b), len(b))
        ya = a.Label.values[ia]
        yb = b.Label.values[ib]
        if len(np.unique(ya)) < 2 or len(np.unique(yb)) < 2:
            continue
        diffs.append(
            roc_auc_score(ya, a.seed_mean_prob.values[ia])
            - roc_auc_score(yb, b.seed_mean_prob.values[ib])
        )
    diffs = np.array(diffs)
    pd.DataFrame(
        [
            dict(
                comparison="FoldX computable minus not computable",
                auc_diff=float(np.mean(diffs)),
                ci_low=float(np.percentile(diffs, pct_lo)),
                ci_high=float(np.percentile(diffs, pct_hi)),
                n_boot_valid=len(diffs),
            )
        ]
    ).to_csv(out / "subgroup_auc_differences.csv", index=False)
    print("subgroup outputs complete")


if __name__ == "__main__":
    main()
