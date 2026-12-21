#!/usr/bin/env python3
"""Build main Table 2 (8-row repeated CV summary) from pan-gene breakdown results.

Author: Research Team (refactor)
Created: 2026-12-20
Inputs: results/intermediate/dedup_v1_rerun/pangene_breakdown_summary.csv.
Outputs: results/tables/Table2_ML_performance.csv.
Usage: python3 scripts/33_make_table2.py --config config/config.yaml
"""
import argparse
import pandas as pd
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
    pb = pd.read_csv(output_path(cfg, "dedup_v1_rerun/pangene_breakdown_summary.csv"))
    gmap = {
        "brca630_six": ("BRCA1/2 six-feature (primary)", 630),
        "brca630_seven": ("BRCA1/2 seven-feature (sensitivity)", 630),
        "atm99_six": ("ATM only six-feature", 99),
        "atm99_seven": ("ATM only seven-feature", 99),
        "nonbrca167_six": ("Pooled non-BRCA (8 genes) six-feature", 167),
        "nonbrca167_seven": ("Pooled non-BRCA (8 genes) seven-feature", 167),
        "pangene797_six": ("All 10 genes six-feature", 797),
        "pangene797_seven": ("All 10 genes seven-feature", 797),
    }
    rows = []
    for k, (name, n) in gmap.items():
        z = pb.loc[pb.model == k].iloc[0]
        rows.append(
            {
                "Model": name,
                "N": n,
                "AUC": f"{z.auc_mean:.3f}",
                "AUC SD": f"{z.auc_sd:.3f}",
                "PR-AUC": f"{z.pr_auc_mean:.3f}",
                "Sensitivity": f"{z.sensitivity_mean:.3f}",
                "Specificity": f"{z.specificity_mean:.3f}",
                "Brier": f"{z.brier_mean:.3f}",
            }
        )
    dest = Path(cfg["paths"]["tables_dir"]) / "Table2_ML_performance.csv"
    dest.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(dest, index=False)
    print("wrote Table2 8 rows ->", dest)


if __name__ == "__main__":
    main()
