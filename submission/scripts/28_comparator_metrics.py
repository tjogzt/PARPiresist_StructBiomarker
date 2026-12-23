#!/usr/bin/env python3
"""Comparator coverage, matched-subset AUCs and paired bootstrap AUC differences for BRCA630 and SGE primary sets.

Author: Research Team (refactor)
Created: 2026-12-20
Inputs: results/intermediate/enhance_004/{comparator_scores_raw,oof_seed_mean_predictions,sge_predictions}.csv;
        results/intermediate/enhance_005/sge_primary_comparator_scores_by_protein.csv; inputs.alpha_missense.
Outputs: results/intermediate/enhance_004/{comparator_coverage,comparator_auc,comparator_paired_differences}.csv;
         results/intermediate/enhance_005/{sge_comparator_auc,sge_comparator_paired_differences,sge_comparator_EVE_missing}.csv.
Usage: python3 scripts/28_comparator_metrics.py --config config/config.yaml
"""
import argparse
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
import importlib

_common = importlib.import_module("01_common_utilities")
load_config = _common.load_config
add_config_argument = _common.add_config_argument
input_path = _common.input_path
output_path = _common.output_path


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    add_config_argument(ap)
    args = ap.parse_args()
    cfg = load_config(args.config)
    # Resolve operating thresholds and confidence limits from config.yaml; no numeric cut-offs are embedded below.
    ci = float(cfg["bootstrap"]["ci"])
    pct_lo = 100.0 * (1.0 - ci) / 2.0
    pct_hi = 100.0 - pct_lo
    INT = output_path(cfg, "enhance_004/comparator_coverage.csv").parent
    nboot = int(cfg["bootstrap"]["n"])
    seed = int(cfg["sge"]["bootstrap_seed"])

    def boot_auc_factory():
        rng = np.random.default_rng(seed)

        def boot_auc(y, s):
            vals = []
            n = len(y)
            y = np.asarray(y)
            s = np.asarray(s)
            for _ in range(nboot):
                idx = rng.integers(0, n, n)
                yy = y[idx]
                if len(np.unique(yy)) < 2:
                    continue
                vals.append(roc_auc_score(yy, s[idx]))
            return np.percentile(vals, [pct_lo, pct_hi]) if vals else (np.nan, np.nan)

        return rng, boot_auc

    c = pd.read_csv(INT / "comparator_scores_raw.csv")
    o = pd.read_csv(INT / "oof_seed_mean_predictions.csv")
    m = c.merge(
        o[["Gene", "AA_Change", "seed_mean_prob", "Label"]],
        on=["Gene", "AA_Change"],
        how="inner",
        suffixes=("_c", ""),
    )
    assert (m.Label_c == m.Label).all()
    comps = ["REVEL", "BayesDel", "ClinPred", "EVE"]
    cov = []
    for k in comps:
        n = int(m[k].notna().sum())
        cov.append(
            dict(comparator=k, n_total=len(m), n_scored=n, coverage_pct=round(100 * n / len(m), 1))
        )
    pd.DataFrame(cov).to_csv(INT / "comparator_coverage.csv", index=False)
    rng, boot_auc = boot_auc_factory()
    auc_rows = []
    diff_rows = []
    for k in ["REVEL", "BayesDel", "ClinPred"]:
        x = m[m[k].notna()].copy()
        y = x.Label.values.astype(int)
        auc_comp = roc_auc_score(y, x[k])
        lo, hi = boot_auc(y, x[k].values)
        auc_model = roc_auc_score(y, x.seed_mean_prob)
        ml, mh = boot_auc(y, x.seed_mean_prob.values)
        auc_rows.append(
            dict(
                comparator=k,
                n=len(x),
                n_pathogenic=int((y == 1).sum()),
                n_benign=int((y == 0).sum()),
                AUC=auc_comp,
                AUC_lo=lo,
                AUC_hi=hi,
            )
        )
        auc_rows.append(
            dict(
                comparator="Six-feature model (same matched set)",
                n=len(x),
                n_pathogenic=int((y == 1).sum()),
                n_benign=int((y == 0).sum()),
                AUC=auc_model,
                AUC_lo=ml,
                AUC_hi=mh,
            )
        )
        vals = []
        for _ in range(nboot):
            idx = rng.integers(0, len(x), len(x))
            yy = y[idx]
            if len(np.unique(yy)) < 2:
                continue
            vals.append(
                roc_auc_score(yy, x.seed_mean_prob.values[idx])
                - roc_auc_score(yy, x[k].values[idx])
            )
        vals = np.array(vals)
        diff_rows.append(
            dict(
                comparator=k,
                n=len(x),
                auc_six_feature=auc_model,
                auc_comparator=auc_comp,
                delta_auc_model_minus_comparator=float(np.mean(vals)),
                ci_low=float(np.percentile(vals, pct_lo)),
                ci_high=float(np.percentile(vals, pct_hi)),
                prob_model_better=float((vals > 0).mean()),
                n_boot_valid=len(vals),
            )
        )
    pd.DataFrame(auc_rows).to_csv(INT / "comparator_auc.csv", index=False)
    pd.DataFrame(diff_rows).to_csv(INT / "comparator_paired_differences.csv", index=False)
    print("BRCA630 comparator AUC:")
    print(pd.DataFrame(auc_rows).round(4).to_string(index=False))
    # SGE primary comparators
    OUT5 = output_path(cfg, "enhance_005/sge_comparator_auc.csv").parent
    sge = pd.read_csv(INT / "sge_predictions.csv")
    prim = sge[(~sge.in_630) & (sge.func_class_source.isin(["FUNC", "LOF"]))].copy()
    prim["y"] = (prim.func_class_source == "LOF").astype(int)
    comp = pd.read_csv(OUT5 / "sge_primary_comparator_scores_by_protein.csv")
    prim = prim.merge(
        comp[["AA_Change", "REVEL", "BayesDel", "ClinPred", "EVE"]], on="AA_Change", how="left"
    )
    am = pd.read_csv(
        input_path(cfg, "alpha_missense"),
        sep="\t",
        comment="#",
        header=None,
        names=[
            "chr",
            "pos",
            "ref",
            "alt",
            "assembly",
            "uniprot",
            "transcript",
            "protein_variant",
            "am_score",
            "am_class",
        ],
        dtype={"protein_variant": str},
    )
    am = am[am.uniprot == "P38398"].drop_duplicates("protein_variant")[
        ["protein_variant", "am_score", "am_class"]
    ]
    prim["protein_variant"] = prim["protein_variant_1letter"].str[2:]
    prim = prim.merge(am, on="protein_variant", how="left")
    print(
        "SGE primary n",
        len(prim),
        "AM matched",
        int(prim.am_score.notna().sum()),
        "REVEL",
        int(prim.REVEL.notna().sum()),
        "BayesDel",
        int(prim.BayesDel.notna().sum()),
        "ClinPred",
        int(prim.ClinPred.notna().sum()),
        "EVE",
        int(prim.EVE.notna().sum()),
    )
    rows = []
    diffs = []
    rng, boot_auc = (
        boot_auc_factory()
    )  # fresh stream for SGE comparator metrics (matches frozen enhance_005)
    for name, col in [
        ("AlphaMissense", "am_score"),
        ("REVEL", "REVEL"),
        ("BayesDel", "BayesDel"),
        ("ClinPred", "ClinPred"),
    ]:
        x = prim[prim[col].notna()].copy()
        y = x.y.values
        s = x[col].values
        p = x.pred_prob.values
        assert len(np.unique(y)) == 2
        auc = roc_auc_score(y, s)
        lo, hi = boot_auc(y, s)
        auc_m = roc_auc_score(y, p)
        ml, mh = boot_auc(y, p)
        vals = []
        for _ in range(nboot):
            idx = rng.integers(0, len(x), len(x))
            yy = y[idx]
            if len(np.unique(yy)) < 2:
                continue
            vals.append(roc_auc_score(yy, p[idx]) - roc_auc_score(yy, s[idx]))
        vals = np.array(vals)
        rows.append(
            dict(
                comparator=name,
                n_matched=len(x),
                n_FUNC=int((y == 0).sum()),
                n_LOF=int((y == 1).sum()),
                coverage_pct=round(100 * len(x) / len(prim), 1),
                AUC_comparator=auc,
                AUC_comparator_lo=lo,
                AUC_comparator_hi=hi,
                AUC_six_feature_same_set=auc_m,
                AUC_six_feature_lo=ml,
                AUC_six_feature_hi=mh,
            )
        )
        diffs.append(
            dict(
                comparator=name,
                n_matched=len(x),
                AUC_comparator=auc,
                AUC_six_feature=auc_m,
                delta_AUC_model_minus_comparator=float(vals.mean()),
                delta_CI_low=float(np.percentile(vals, pct_lo)),
                delta_CI_high=float(np.percentile(vals, pct_hi)),
            )
        )
    pd.DataFrame(rows).to_csv(OUT5 / "sge_comparator_auc.csv", index=False)
    pd.DataFrame(diffs).to_csv(OUT5 / "sge_comparator_paired_differences.csv", index=False)
    pd.DataFrame(
        [
            dict(
                comparator="EVE",
                n_matched=0,
                coverage_pct=0.0,
                note="not available from MyVariant.info/dbNSFP fields; no approximation",
            )
        ]
    ).to_csv(OUT5 / "sge_comparator_EVE_missing.csv", index=False)
    print("SGE comparator AUC:")
    print(pd.DataFrame(rows).round(4).to_string(index=False))


if __name__ == "__main__":
    main()
