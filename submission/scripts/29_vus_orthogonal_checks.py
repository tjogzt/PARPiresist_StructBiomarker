#!/usr/bin/env python3
"""VUS primary predictions vs SGE functional calls and post-snapshot ClinVar classifications.

Author: Research Team (refactor)
Created: 2026-12-20
Inputs: results/intermediate/dedup_v1_rerun/vus_predictions_4models_v1_clean.csv; enhance_004/sge_predictions.csv; enhance_004/clinvar_new_predictions.csv.
Outputs: results/intermediate/enhance_004/{vus_sge_overlap,vus_postsnapshot_clinvar_crosstab,vus_postsnapshot_clinvar_summary}.csv.
Usage: python3 scripts/29_vus_orthogonal_checks.py --config config/config.yaml
"""
import argparse
import numpy as np, pandas as pd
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
    OUT = output_path(cfg, "enhance_004/vus_sge_overlap.csv").parent
    v = pd.read_csv(output_path(cfg, "dedup_v1_rerun/vus_predictions_4models_v1_clean.csv"))
    v["primary_prob"] = v["Pred_Prob_BRCAonly_six"]
    v["primary_class"] = np.where(v.primary_prob > thr, "likely_pathogenic", "likely_benign")
    v["high_conf"] = (v.primary_prob > hi_thr) | (v.primary_prob < lo_thr)
    s = pd.read_csv(OUT / "sge_predictions.csv")
    m = v.merge(
        s[["Gene", "AA_Change", "func_class_source", "func_class_resolved"]],
        on=["Gene", "AA_Change"],
        how="inner",
    )
    rows = []
    for cls in ["likely_pathogenic", "likely_benign"]:
        x = m[m.primary_class == cls]
        rows.append(
            dict(
                primary_class=cls,
                total_vus=int((v.primary_class == cls).sum()),
                covered_by_sge=len(x),
                SGE_LOF=int((x.func_class_source == "LOF").sum()),
                SGE_FUNC=int((x.func_class_source == "FUNC").sum()),
                SGE_INT=int((x.func_class_source == "INT").sum()),
                SGE_DISCORDANT=int((x.func_class_source == "DISCORDANT").sum()),
                pct_LOF_of_all=round(
                    100
                    * (x.func_class_source == "LOF").sum()
                    / max((v.primary_class == cls).sum(), 1),
                    2,
                ),
                pct_LOF_of_covered=round(
                    100 * (x.func_class_source == "LOF").sum() / max(len(x), 1), 2
                ),
            )
        )
    pd.DataFrame(rows).to_csv(OUT / "vus_sge_overlap.csv", index=False)
    print(pd.DataFrame(rows).to_string(index=False))
    cv = pd.read_csv(OUT / "clinvar_new_predictions.csv")
    mm = v.merge(
        cv[
            [
                "Gene",
                "AA_Change",
                "Label",
                "ClinicalSignificance",
                "LastEvaluated",
                "pred_prob",
                "pred_class_0.5",
            ]
        ],
        on=["Gene", "AA_Change"],
        how="inner",
        suffixes=("_vus", "_cv"),
    )
    print("New ClinVar variants overlapping VUS set:", len(mm), "of", len(cv))
    ct = pd.crosstab(mm.primary_class, mm.Label_cv, margins=True)
    ct.to_csv(OUT / "vus_postsnapshot_clinvar_crosstab.csv")
    lp = mm[mm.primary_class == "likely_pathogenic"]
    lb = mm[mm.primary_class == "likely_benign"]
    summ = pd.DataFrame(
        [
            dict(
                subset=f"primary_likely_pathogenic ({int((v.primary_class == 'likely_pathogenic').sum())})",
                overlap_n=len(lp),
                new_P_LP=int((lp.Label_cv == 1).sum()),
                new_B_LB=int((lp.Label_cv == 0).sum()),
                concordant=int((lp.Label_cv == 1).sum()),
                agreement_pct=round(100 * (lp.Label_cv == 1).sum() / max(len(lp), 1), 1),
            ),
            dict(
                subset=f"primary_likely_benign ({int((v.primary_class == 'likely_benign').sum())})",
                overlap_n=len(lb),
                new_P_LP=int((lb.Label_cv == 1).sum()),
                new_B_LB=int((lb.Label_cv == 0).sum()),
                concordant=int((lb.Label_cv == 0).sum()),
                agreement_pct=round(100 * (lb.Label_cv == 0).sum() / max(len(lb), 1), 1),
            ),
        ]
    )
    summ.to_csv(OUT / "vus_postsnapshot_clinvar_summary.csv", index=False)
    print(summ.to_string(index=False))
    print("new ClinVar not in VUS snapshot:", len(cv) - len(mm))


if __name__ == "__main__":
    main()
