#!/usr/bin/env python3
"""Add BLOSUM62, Grantham and Combined_score to integrated BRCA features.

Author: Research Team (refactor)
Created: 2026-12-20
Inputs: results/intermediate/processed/features_integrated.csv.
Outputs: results/intermediate/processed/features_scored.csv.
Usage: python3 scripts/05_score_sequence_features.py --config config/config.yaml
"""
import argparse
import importlib

_common = importlib.import_module("01_common_utilities")
load_config = _common.load_config
add_config_argument = _common.add_config_argument
output_path = _common.output_path
sequence_scores = _common.sequence_scores


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    add_config_argument(ap)
    args = ap.parse_args()
    cfg = load_config(args.config)
    inp = output_path(cfg, "processed/features_integrated.csv")
    if not inp.is_file():
        raise SystemExit(f"ERROR: missing input {inp}")
    import pandas as pd

    d = pd.read_csv(inp)
    vals = [sequence_scores(a, b, cfg) for a, b in zip(d.Ref_AA, d.Alt_AA)]
    d["BLOSUM62"] = [v[0] for v in vals]
    d["Grantham"] = [v[1] for v in vals]
    d["Combined_score"] = [v[2] for v in vals]
    out = output_path(cfg, "processed/features_scored.csv")
    d.to_csv(out, index=False)
    print(f"wrote {len(d)} scored rows -> {out}")


if __name__ == "__main__":
    main()
