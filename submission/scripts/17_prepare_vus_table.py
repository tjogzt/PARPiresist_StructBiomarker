#!/usr/bin/env python3
"""Deduplicate VUS ClinVar records to unique protein variants for prediction.

Author: Research Team (refactor)
Created: 2026-12-20
Inputs: results/intermediate/processed/brca_vus_with_features.csv (10,708 records).
Outputs: results/intermediate/dedup_v1_rerun/vus_unique_input.csv (5,238 rows).
Usage: python3 scripts/17_prepare_vus_table.py --config config/config.yaml
Rule: group by (Gene, AA_Change); keep first record, replace only when a later record has strictly higher Review_score.
"""
import argparse
from collections import OrderedDict
import pandas as pd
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
    src = output_path(cfg, "processed/brca_vus_with_features.csv")
    if not src.is_file():
        raise SystemExit(f"ERROR: missing {src} (run 05 first)")
    v = pd.read_csv(src)
    keep = OrderedDict()
    for _, r in v.iterrows():
        key = (r["Gene"], r["AA_Change"])
        if key not in keep or int(r["Review_score"]) > int(keep[key]["Review_score"]):
            keep[key] = r.copy()
    u = pd.DataFrame(list(keep.values())).reset_index(drop=True)
    u = u.rename(columns={"_ref_aa": "X_ref_aa", "_pos": "X_pos", "_alt_aa": "X_alt_aa"})
    u["Combined_score"] = u["Combined_score"].round(3)
    expected = int(cfg["cohorts"]["expected_vus_unique_n"])
    if len(u) != expected:
        raise SystemExit(f"ERROR: unique VUS rows {len(u)} != {expected}")
    out = output_path(cfg, "dedup_v1_rerun/vus_unique_input.csv")
    u.to_csv(out, index=False)
    print(f"wrote {len(u)} unique VUS rows -> {out}")


if __name__ == "__main__":
    main()
