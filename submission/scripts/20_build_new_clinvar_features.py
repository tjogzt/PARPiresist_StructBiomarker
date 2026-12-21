#!/usr/bin/env python3
"""Build the temporal ClinVar validation feature table (classifications after snapshot cutoff).

Author: Research Team (refactor)
Created: 2026-12-20
Inputs: inputs.clinvar_validation_tsv; results/intermediate/dedup_v1/features_brca_dedup_v1.csv.
Outputs: results/intermediate/enhance_004/clinvar_new_variants_features.csv.
Usage: python3 scripts/20_build_new_clinvar_features.py --config config/config.yaml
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
AA_3TO1 = _common.AA_3TO1


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    add_config_argument(ap)
    args = ap.parse_args()
    cfg = load_config(args.config)
    src_path = input_path(cfg, "clinvar_validation_tsv")
    if not src_path.is_file():
        raise SystemExit(f"ERROR: missing ClinVar validation TSV: {src_path}")
    b = pd.read_csv(src_path, sep="\t", dtype=str).rename(columns={"#AlleleID": "AlleleID"})
    b["LastEval"] = pd.to_datetime(b["LastEvaluated"], errors="coerce", format="%b %d, %Y")
    b["AA_Change"] = b["Name"].str.extract(r"\(p\.([A-Z][a-z]{2}\d+[A-Z][a-z]{2})\)")[0]
    vc = cfg["clinvar"]["validation"]
    x = b[b.Assembly == vc["assembly"]].copy()
    sig_map = {s: 1 for s in cfg["clinvar"]["pathogenic_labels"]}
    sig_map.update({s: 0 for s in cfg["clinvar"]["benign_labels"]})
    x = x[x.ClinicalSignificance.isin(sig_map)].copy()
    x["Label"] = x.ClinicalSignificance.map(sig_map)
    x = x[x.ReviewStatus.isin(vc["review_statuses"])].copy()
    x = x[x.LastEval > pd.Timestamp(vc["last_evaluated_after"])].copy()
    x = x[x.AA_Change.notna()].copy()
    if vc.get("exclude_termination", True):
        x = x[~x.AA_Change.str.contains("Ter", na=False)].copy()
    tr = pd.read_csv(output_path(cfg, "dedup_v1/features_brca_dedup_v1.csv"))
    trset = set(tr.AA_Change)
    if vc.get("exclude_training_overlap", True):
        x = x[~x.AA_Change.isin(trset)].copy()
    x["Review_score"] = np.where(x.ReviewStatus == cfg["clinvar"]["expert_review_status"], 4, 3)
    x["ClinVar_ID"] = x["AlleleID"].astype(str)
    x["_cidnum"] = pd.to_numeric(x.ClinVar_ID, errors="coerce")
    x = x.sort_values(["Review_score", "_cidnum"], ascending=[False, True]).drop_duplicates(
        ["GeneSymbol", "AA_Change"]
    )
    x = x.rename(columns={"GeneSymbol": "Gene"})
    x["Gene"] = x["Gene"].str.strip()
    x["Position"] = x["AA_Change"].str.extract(r"(\d+)")[0].astype(int)
    rows = []
    for r in x.itertuples(index=False):
        # AA_Change in this source is three-letter form after p. (e.g. Ala938Pro); split via regex
        mm = re.match(r"^([A-Za-z]{3})(\d+)([A-Za-z]{3})$", str(r.AA_Change))
        ref3, pos_s, alt3 = mm.groups()
        pos = int(pos_s)
        bl, gr, comb = sequence_scores(ref3, alt3, cfg)
        dom, imp = get_domain(r.Gene, pos, cfg)
        ppi, _ = is_ppi_interface(r.Gene, pos, cfg)
        rows.append(
            {
                "Gene": r.Gene,
                "AA_Change": "p." + str(r.AA_Change),
                "Position": pos,
                "ref1": AA_3TO1.get(ref3),
                "alt1": AA_3TO1.get(alt3),
                "Label": int(r.Label),
                "ClinVar_ID": str(r.ClinVar_ID),
                "ClinicalSignificance": r.ClinicalSignificance,
                "ReviewStatus": r.ReviewStatus,
                "Review_score": int(r.Review_score),
                "LastEvaluated": r.LastEvaluated,
                "BLOSUM62": bl,
                "Grantham": gr,
                "Combined_score": comb,
                "Domain": dom,
                "Domain_importance": imp,
                "In_functional_domain": int(dom != "Other"),
                "Is_PPI_interface": ppi,
            }
        )
    out = pd.DataFrame(rows)
    if len(out) != 69:
        raise SystemExit(f"ERROR: new ClinVar cohort rows {len(out)} != 69")
    dest = output_path(cfg, "enhance_004/clinvar_new_variants_features.csv")
    out.to_csv(dest, index=False)
    print("input sha256", hashlib.sha256(src_path.read_bytes()).hexdigest())
    print("feature table", len(out), out.Label.value_counts().to_dict(), "->", dest)


if __name__ == "__main__":
    main()
