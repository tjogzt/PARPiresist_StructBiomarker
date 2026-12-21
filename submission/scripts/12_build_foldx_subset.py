#!/usr/bin/env python3
"""Build the 167-variant FoldX subset and canonical foldx_fair_merged table.

Author: Research Team (refactor)
Created: 2026-12-20
Inputs: results/intermediate/dedup_v1/features_brca_dedup_v1.csv;
        inputs.foldx_results_ordered (frozen FoldX 5.1 BuildModel results; external engine output).
Outputs: results/intermediate/dedup_v1/foldx_subset_167_v1.csv; results/intermediate/foldx_fair_merged.csv.
Usage: python3 scripts/12_build_foldx_subset.py --config config/config.yaml
"""
import argparse
import pandas as pd
import importlib

_common = importlib.import_module("01_common_utilities")
load_config = _common.load_config
add_config_argument = _common.add_config_argument
input_path = _common.input_path
output_path = _common.output_path

AA3 = {
    "Ala": "A",
    "Arg": "R",
    "Asn": "N",
    "Asp": "D",
    "Cys": "C",
    "Gln": "Q",
    "Glu": "E",
    "Gly": "G",
    "His": "H",
    "Ile": "I",
    "Leu": "L",
    "Lys": "K",
    "Met": "M",
    "Phe": "F",
    "Pro": "P",
    "Ser": "S",
    "Thr": "T",
    "Trp": "W",
    "Tyr": "Y",
    "Val": "V",
}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    add_config_argument(ap)
    args = ap.parse_args()
    cfg = load_config(args.config)
    bpath = output_path(cfg, "dedup_v1/features_brca_dedup_v1.csv")
    regenerated = output_path(cfg, "processed/foldx_buildmodel_ordered_results.csv")
    fpath = regenerated if regenerated.is_file() else input_path(cfg, "foldx_results_ordered")
    if not bpath.is_file():
        raise SystemExit(f"ERROR: missing {bpath} (run 10 first)")
    if not fpath.is_file():
        raise SystemExit(f"ERROR: missing frozen FoldX results: {fpath}")
    b = pd.read_csv(bpath)
    f = pd.read_csv(fpath)
    ok = f[f.status == "ok"].copy()
    b["ref1"] = b.Ref_AA.map(AA3)
    b["alt1"] = b.Alt_AA.map(AA3)
    mg = ok.merge(b, on=["Gene", "Position", "ref1", "alt1"], how="left", validate="one_to_one")
    if len(mg) != 167 or mg.AA_Change.isna().any() or not mg.Label.isin([0, 1]).all():
        raise SystemExit(f"ERROR: FoldX merge validation failed: rows={len(mg)}")
    cols = [
        "Gene",
        "Position",
        "ref1",
        "alt1",
        "foldx_ddg",
        "foldx_sd",
        "status",
        "AA_Change",
        "ClinVar_ID",
        "Domain",
        "Domain_importance",
        "In_functional_domain",
        "Is_PPI_interface",
        "Review_score",
        "Label",
        "BLOSUM62",
        "Grantham",
        "Combined_score",
    ]
    out = output_path(cfg, "dedup_v1/foldx_subset_167_v1.csv")
    mg[cols].to_csv(out, index=False)
    fair = mg.rename(
        columns={
            "Combined_score": "Combined",
            "Domain_importance": "DomainImp",
            "In_functional_domain": "InDom",
            "Is_PPI_interface": "PPI",
        }
    )
    fair_cols = [
        "Gene",
        "Position",
        "ref1",
        "alt1",
        "foldx_ddg",
        "foldx_sd",
        "status",
        "Label",
        "BLOSUM62",
        "Grantham",
        "Combined",
        "DomainImp",
        "InDom",
        "PPI",
    ]
    fair = fair[fair_cols].copy()
    for c in ["BLOSUM62", "Grantham", "Combined", "DomainImp", "InDom", "PPI"]:
        fair[c] = fair[c].astype(float)
    fp = output_path(cfg, "foldx_fair_merged.csv")
    fair.to_csv(fp, index=False)
    print(
        f"wrote FoldX subset {len(mg)} rows (pathogenic {int(mg.Label.sum())}, benign {int((mg.Label==0).sum())}) -> {out}; fair merged -> {fp}"
    )


if __name__ == "__main__":
    main()
