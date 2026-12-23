#!/usr/bin/env python3
"""Match AlphaMissense scores to the frozen BRCA feature table (no substitute values).

Author: Research Team (refactor)
Created: 2026-12-20
Inputs: results/intermediate/processed/features_scored.csv; inputs.alpha_missense.
Outputs: results/intermediate/processed/features_with_am.csv (633 rows; 621 unique variants).
Usage: python3 scripts/08_match_alphamissense.py --config config/config.yaml
"""
import argparse, re
import pandas as pd
import importlib

_common = importlib.import_module("01_common_utilities")
load_config = _common.load_config
add_config_argument = _common.add_config_argument
input_path = _common.input_path
output_path = _common.output_path
AA1TO3 = _common.AA1TO3


def to3(pv: str):
    m = re.match(r"^([A-Z])(\d+)([A-Z])$", str(pv))
    if not m:
        return None
    r, pos, a = m.groups()
    if r not in AA1TO3 or a not in AA1TO3:
        return None
    return f"p.{AA1TO3[r]}{pos}{AA1TO3[a]}"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    add_config_argument(ap)
    args = ap.parse_args()
    cfg = load_config(args.config)
    fs = output_path(cfg, "processed/features_scored.csv")
    am_path = input_path(cfg, "alpha_missense")
    if not fs.is_file():
        raise SystemExit(f"ERROR: missing input {fs}")
    if not am_path.is_file():
        raise SystemExit(f"ERROR: missing AlphaMissense file: {am_path}")
    s = pd.read_csv(fs)
    cols = [
        "chrom",
        "pos",
        "ref",
        "alt",
        "genome",
        "uniprot_id",
        "transcript_id",
        "protein_variant",
        "am_pathogenicity",
        "am_class",
    ]
    am = pd.read_csv(am_path, sep="\t", comment="#", names=cols, dtype=str)
    am = am[am.uniprot_id.isin(["P38398", "P51587"])].copy()
    am["Gene"] = am.uniprot_id.map({"P38398": "BRCA1", "P51587": "BRCA2"})
    am["AA_Change"] = am.protein_variant.map(to3)
    am["am_score"] = pd.to_numeric(am.am_pathogenicity, errors="coerce")
    am = am[am.AA_Change.notna() & am.am_score.notna()].copy()
    g = (
        am.groupby(["Gene", "AA_Change"])
        .agg(
            am_score=("am_score", "max"), am_class=("am_class", lambda x: x.value_counts().idxmax())
        )
        .reset_index()
    )
    g["am_score"] = g.am_score.round(4)
    m = s.merge(g, on=["Gene", "AA_Change"], how="inner")
    # Frozen features_with_am schema excludes sequence-score columns.
    m = m.drop(columns=[c for c in ["BLOSUM62", "Grantham", "Combined_score"] if c in m.columns])
    expected = int(cfg["cohorts"]["expected_am_matched_unique_n"])
    if m[["Gene", "AA_Change"]].drop_duplicates().shape[0] != expected:
        raise SystemExit(f"ERROR: AlphaMissense matched unique count != {expected}")
    out = output_path(cfg, "processed/features_with_am.csv")
    m.to_csv(out, index=False)
    print(
        f"wrote {len(m)} matched rows ({m[['Gene','AA_Change']].drop_duplicates().shape[0]} unique) -> {out}"
    )


if __name__ == "__main__":
    main()
