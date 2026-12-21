#!/usr/bin/env python3
"""Extract BRCA1/2 variants of uncertain significance and compute frozen features.

Author: Research Team (refactor)
Created: 2026-12-20
Inputs: data/external/clinvar.tsv.gz.
Outputs: results/intermediate/processed/brca_vus_with_features.csv (10,708 ClinVar records; unified training PPI boundaries).
Usage: python3 scripts/06_build_vus_features.py --config config/config.yaml
"""
import argparse, csv, gzip, re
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
    raw = input_path(cfg, "clinvar_raw")
    if not raw.is_file():
        raise SystemExit(f"ERROR: missing raw ClinVar: {raw}")
    pat = re.compile(cfg["clinvar"]["protein_change_regex"])
    rows = []
    with gzip.open(raw, "rt") as fh:
        fh.readline()
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if (
                len(p) < 26
                or p[4] not in cfg["cohorts"]["brca_genes"]
                or p[1] != cfg["clinvar"]["accepted_variant_type"]
            ):
                continue
            m = pat.search(p[2])
            if not m:
                continue
            ref, pos_s, alt = m.groups()
            if alt == "Ter" or ref not in AA_3TO1 or ref == alt:
                continue
            sig, review, last = p[6], p[24], p[8]
            low = sig.lower()
            if "uncertain" not in low:
                continue  # VUS records only
            low_rv = review.lower()
            if "expert panel" in low_rv:
                rs = cfg["clinvar"]["review_score_map"]["expert_panel"]
            elif "multiple submitter" in low_rv:
                rs = cfg["clinvar"]["review_score_map"]["multiple_submitters_no_conflicts"]
            elif "single submitter" in low_rv:
                rs = cfg["clinvar"]["review_score_map"]["single_submitter"]
            else:
                rs = cfg["clinvar"]["review_score_map"]["other"]
            pos = int(pos_s)
            bl, gr, comb = sequence_scores(ref, alt, cfg)
            dom, imp = get_domain(p[4], pos, cfg)
            ppi, partner = is_ppi_interface(p[4], pos, cfg)
            rows.append(
                {
                    "Gene": p[4],
                    "AA_Change": f"p.{ref}{pos}{alt}",
                    "_ref_aa": ref,
                    "_pos": pos,
                    "_alt_aa": alt,
                    "Label": "VUS",
                    "ClinicalSignificance": sig,
                    "Review_score": rs,
                    "ReviewStatus": review,
                    "LastEvaluated": last,
                    "BLOSUM62": int(bl) if bl == bl else 0,
                    "Grantham": int(gr) if gr == gr else 0,
                    "Combined_score": (-bl + gr / 200.0) if (bl == bl and gr == gr) else 0,
                    "Domain": dom,
                    "Domain_importance": imp,
                    "In_functional_domain": int(dom != "Other"),
                    "Is_PPI_interface": ppi,
                    "PPI_partner": partner,
                }
            )
    if not rows:
        raise SystemExit("ERROR: no VUS records parsed")
    out = output_path(cfg, "processed/brca_vus_with_features.csv")
    with out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {len(rows)} VUS records -> {out}")


if __name__ == "__main__":
    main()
