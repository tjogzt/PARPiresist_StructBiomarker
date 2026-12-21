#!/usr/bin/env python3
"""Build the 986-record 10-gene feature table (features_pangene_v2 equivalent).

Author: Research Team (refactor)
Created: 2026-12-20
Inputs: results/intermediate/processed/features_scored.csv; results/intermediate/processed/clinvar_<GENE>_highconf.csv.
Outputs: results/intermediate/processed/features_pangene_v2.csv.
Usage: python3 scripts/07_build_pangene_features.py --config config/config.yaml
"""
import argparse
import pandas as pd
import importlib

_common = importlib.import_module("01_common_utilities")
load_config = _common.load_config
add_config_argument = _common.add_config_argument
output_path = _common.output_path
sequence_scores = _common.sequence_scores
get_pan_gene_domain = _common.get_pan_gene_domain

COLS = [
    "Gene",
    "Position",
    "AA_Change",
    "BLOSUM62",
    "Grantham",
    "Combined_score",
    "Domain",
    "Domain_importance",
    "In_functional_domain",
    "Is_PPI_interface",
    "Review_score",
    "Label",
]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    add_config_argument(ap)
    args = ap.parse_args()
    cfg = load_config(args.config)
    brca_p = output_path(cfg, "processed/features_scored.csv")
    if not brca_p.is_file():
        raise SystemExit(f"ERROR: missing input {brca_p} (run 04 first)")
    brca = pd.read_csv(brca_p)[COLS].copy()
    out_dir = output_path(cfg, "processed")
    parts = [brca]
    for gene in [g for g in cfg["cohorts"]["hrd_panel"] if g not in cfg["cohorts"]["brca_genes"]]:
        p = out_dir / f"clinvar_{gene}_highconf.csv"
        if not p.is_file():
            raise SystemExit(f"ERROR: missing {p} (run 02 first)")
        hc = pd.read_csv(p)
        rows = []
        for _, r in hc.iterrows():
            dom, imp, indom = get_pan_gene_domain(gene, int(r["_pos"]), cfg)
            bl, gr, comb = sequence_scores(r["_ref_aa"], r["_alt_aa"], cfg)
            rows.append(
                {
                    "Gene": gene,
                    "Position": int(r["_pos"]),
                    "AA_Change": r["AA_Change"],
                    "BLOSUM62": int(bl),
                    "Grantham": int(gr),
                    "Combined_score": comb,
                    "Domain": dom,
                    "Domain_importance": imp,
                    "In_functional_domain": indom,
                    "Is_PPI_interface": 0,
                    "Review_score": int(r["Review_score"]),
                    "Label": 1 if str(r["Label"]) == "Pathogenic" else 0,
                }
            )
        parts.append(pd.DataFrame(rows))
    out = pd.concat(parts, ignore_index=True)
    if len(out) != int(cfg["cohorts"]["pan_gene_expected_n"]):
        raise SystemExit(
            f"ERROR: pan-gene rows {len(out)} != {cfg['cohorts']['pan_gene_expected_n']}"
        )
    dest = output_path(cfg, "processed/features_pangene_v2.csv")
    out.to_csv(dest, index=False)
    print(f"wrote {len(out)} rows ({out.Gene.nunique()} genes) -> {dest}")


if __name__ == "__main__":
    main()
