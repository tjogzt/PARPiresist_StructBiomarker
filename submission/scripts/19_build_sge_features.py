#!/usr/bin/env python3
"""Build BRCA1 SGE protein-variant feature table from Findlay 2018 supplementary data.

Author: Research Team (refactor)
Created: 2026-12-20
Inputs: inputs.findlay_sge_xlsx; results/intermediate/dedup_v1/features_brca_dedup_v1.csv.
Outputs: results/intermediate/enhance_004/sge_variants_features.csv.
Usage: python3 scripts/19_build_sge_features.py --config config/config.yaml
"""
import argparse, hashlib, re
import numpy as np, pandas as pd
import importlib

_common = importlib.import_module("01_common_utilities")
load_config = _common.load_config
add_config_argument = _common.add_config_argument
input_path = _common.input_path
output_path = _common.output_path
sequence_scores = _common.sequence_scores
get_domain = _common.get_domain
is_ppi_interface = _common.is_ppi_interface
AA1TO3 = _common.AA1TO3


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    add_config_argument(ap)
    args = ap.parse_args()
    cfg = load_config(args.config)
    inp = input_path(cfg, "findlay_sge_xlsx")
    if not inp.is_file():
        raise SystemExit(f"ERROR: missing Findlay SGE xlsx: {inp}")
    d = pd.read_excel(inp, header=int(cfg["sge"]["excel_header_row"]))
    m = d[
        (d["consequence"].astype(str).str.strip() == cfg["sge"]["consequence"])
        & d["protein_variant"].notna()
    ].copy()

    def conv(pv):
        mm = re.match(r"^p\.([A-Z])(\d+)([A-Z])$", str(pv).strip())
        if not mm:
            return None
        a, pos, b = mm.groups()
        if a not in AA1TO3 or b not in AA1TO3:
            return None
        return f"p.{AA1TO3[a]}{pos}{AA1TO3[b]}"

    m["AA_Change"] = m["protein_variant"].map(conv)
    m = m[m.AA_Change.notna()].copy()
    m["ref1"] = m["protein_variant"].str[2]
    m["alt1"] = m["protein_variant"].str[-1]
    m["Position"] = m["aa_pos"].astype(int)
    g = m.groupby("AA_Change")
    agg = g.agg(
        protein_variant_1letter=("protein_variant", "first"),
        Position=("Position", "first"),
        ref1=("ref1", "first"),
        alt1=("alt1", "first"),
        n_records=("func.class", "size"),
        n_classes=("func.class", "nunique"),
        func_class_mode=("func.class", lambda s: s.value_counts().idxmax()),
        func_score_mean=("function.score.mean", "mean"),
    )
    agg["func_class_source"] = np.where(agg.n_classes == 1, agg.func_class_mode, "DISCORDANT")
    # Class boundaries are configured from the source definition; values are validated against frozen SGE counts in 40.
    fs_min = float(cfg["sge"]["func_score_min"])
    lof_max = float(cfg["sge"]["lof_score_max"])
    agg["func_class_resolved"] = np.where(
        agg.func_score_mean > fs_min, "FUNC", np.where(agg.func_score_mean < lof_max, "LOF", "INT")
    )
    agg = agg.reset_index()
    rows = []
    for r in agg.itertuples():
        bl, gr, comb = sequence_scores(r.ref1, r.alt1, cfg)
        dom, imp = get_domain("BRCA1", int(r.Position), cfg)
        inf = int(dom != "Other")
        ppi, _ = is_ppi_interface("BRCA1", int(r.Position), cfg)
        rows.append(
            dict(r._asdict())
            | {
                "Gene": "BRCA1",
                "BLOSUM62": bl,
                "Grantham": gr,
                "Combined_score": comb,
                "Domain": dom,
                "Domain_importance": imp,
                "In_functional_domain": inf,
                "Is_PPI_interface": ppi,
            }
        )
    out = pd.DataFrame(rows)
    b = pd.read_csv(output_path(cfg, "dedup_v1/features_brca_dedup_v1.csv"))
    out["in_630"] = out["AA_Change"].isin(set(b["AA_Change"]))
    cols = [
        "Gene",
        "protein_variant_1letter",
        "AA_Change",
        "Position",
        "ref1",
        "alt1",
        "n_records",
        "n_classes",
        "func_class_source",
        "func_class_resolved",
        "func_score_mean",
        "BLOSUM62",
        "Grantham",
        "Combined_score",
        "Domain",
        "Domain_importance",
        "In_functional_domain",
        "Is_PPI_interface",
        "in_630",
    ]
    out = out[cols].sort_values(["Position", "AA_Change"])
    dest = output_path(cfg, "enhance_004/sge_variants_features.csv")
    out.to_csv(dest, index=False)
    print("input sha256", hashlib.sha256(inp.read_bytes()).hexdigest())
    print(
        "missense rows",
        len(m),
        "unique protein variants",
        len(out),
        "in630",
        int(out.in_630.sum()),
        "->",
        dest,
    )


if __name__ == "__main__":
    main()
