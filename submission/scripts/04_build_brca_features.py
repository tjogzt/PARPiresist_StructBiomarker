#!/usr/bin/env python3
"""Integrate domain, PPI, review-score and initial-cohort DDG annotations for BRCA variants.

Author: Research Team (refactor)
Created: 2026-12-20
Inputs: inputs.clinvar_brca_highconf; results/intermediate/processed/features_172_variants.csv.
Outputs: results/intermediate/processed/features_integrated.csv.
Usage: python3 scripts/04_build_brca_features.py --config config/config.yaml
"""
import argparse, re
import pandas as pd
import importlib

_common = importlib.import_module("01_common_utilities")
load_config = _common.load_config
add_config_argument = _common.add_config_argument
input_path = _common.input_path
output_path = _common.output_path
get_domain = _common.get_domain
is_ppi_interface = _common.is_ppi_interface


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    add_config_argument(ap)
    args = ap.parse_args()
    cfg = load_config(args.config)
    inp = input_path(cfg, "clinvar_brca_highconf")
    init = output_path(cfg, "processed/features_172_variants.csv")
    if not inp.is_file():
        raise SystemExit(f"ERROR: missing input {inp}")
    if not init.is_file():
        raise SystemExit(f"ERROR: missing input {init} (run 02 first)")
    hc = pd.read_csv(inp, dtype={"ClinVar_ID": str, "ReviewStatus": str})
    # Legacy DDG annotation lookup: canonical features_scored was generated before 10 initial-cohort
    # mutation positions were corrected; DDG columns therefore follow the frozen cleaned table positions.
    # DDG is not one of the six/seven model features; this preserves frozen feature-table columns exactly.
    old = pd.read_csv(input_path(cfg, "initial_cleaned_missense"))
    # initial cohort DDG lookup by Gene + residue position (frozen cleaned positions)
    existing = {}
    for r in old.itertuples():
        m = re.match(r"p\.([A-Z][a-z]?)(\d+)([A-Z][a-z]?)", str(r.Mutation))
        if m:
            existing[(r.Gene, int(m.group(2)))] = float(r.DDG_Precise)
    rows = []
    for _, r in hc.iterrows():
        gene, pos = r["Gene"], int(r["_pos"])
        dom, imp = get_domain(gene, pos, cfg)
        is_ppi, partner = is_ppi_interface(gene, pos, cfg)
        review = str(r["ReviewStatus"])
        if "expert panel" in review:
            rs = cfg["clinvar"]["review_score_map"]["expert_panel"]
        elif "multiple submitters" in review:
            rs = cfg["clinvar"]["review_score_map"]["multiple_submitters_no_conflicts"]
        elif "single submitter" in review:
            rs = cfg["clinvar"]["review_score_map"]["single_submitter"]
        else:
            rs = cfg["clinvar"]["review_score_map"]["other"]
        ddg = existing.get((gene, pos))
        rows.append(
            {
                "Gene": gene,
                "Position": pos,
                "Ref_AA": r["_ref_aa"],
                "Alt_AA": r["_alt_aa"],
                "AA_Change": r["AA_Change"],
                "Domain": dom,
                "Domain_importance": imp,
                "In_functional_domain": int(dom != "Other"),
                "Is_PPI_interface": is_ppi,
                "PPI_partner": partner,
                "Review_score": int(rs),
                "Review_status": review,
                "DDG": ddg,
                "DDG_source": "existing_foldx" if ddg is not None else "missing",
                "Label": 1 if str(r["Label"]) == "Pathogenic" else 0,
                "Label_name": r["Label"],
                "ClinVar_ID": str(r["ClinVar_ID"]),
            }
        )
    out = pd.DataFrame(rows)
    if len(out) != int(cfg["cohorts"]["brca_highconf_expected_n"]):
        raise SystemExit(f"ERROR: integrated rows {len(out)} != expected")
    p = output_path(cfg, "processed/features_integrated.csv")
    out.to_csv(p, index=False)
    print(f"wrote {len(out)} integrated rows -> {p}")


if __name__ == "__main__":
    main()
