#!/usr/bin/env python3
"""Build the initial 172-variant cohort and non-BRCA high-confidence panel cohorts.

Author: Research Team (refactor)
Created: 2026-12-20
Inputs: data/external/clinvar.tsv.gz (raw ClinVar); data/external/initial_cohort/cleaned_missense_variants.csv;
        data/processed/clinvar_missense_highconf.csv (frozen BRCA high-confidence cohort).
Outputs: results/intermediate/processed/clinvar_<GENE>_highconf.csv; features_172_variants.csv.
Usage: python3 scripts/03_build_cohorts.py --config config/config.yaml
Notes: The BRCA 644 high-confidence table is a frozen curated upstream input in v1.1.0/v1.2.0; see docs/provenance.md.
"""
import argparse, csv, gzip, re
from pathlib import Path
import pandas as pd
import importlib

_common = importlib.import_module("01_common_utilities")
load_config = _common.load_config
add_config_argument = _common.add_config_argument
input_path = _common.input_path
output_path = _common.output_path
AA_3TO1 = _common.AA_3TO1


def classify_clinvar(rec, cfg):
    pat = re.compile(cfg["clinvar"]["protein_change_regex"])
    m = pat.search(rec["Name"])
    if not m:
        return None
    ref_aa, pos_str, alt_aa = m.groups()
    if rec["Type"] != cfg["clinvar"]["accepted_variant_type"]:
        return None
    if cfg["clinvar"]["exclude_termination"] and alt_aa == "Ter":
        return None
    if ref_aa not in AA_3TO1:
        return None
    if cfg["clinvar"]["exclude_synonymous"] and ref_aa == alt_aa:
        return None
    sig = rec["ClinicalSignificance"]
    low = sig.lower()
    if "uncertain" in low:
        label = "VUS"
    elif "conflicting" in low:
        label = "Conflict"
    elif "pathogenic" in low or "likely pathogenic" in low:
        label = "Pathogenic"
    elif "benign" in low or "likely benign" in low:
        label = "Benign"
    else:
        return None
    rv = rec["ReviewStatus"]
    rvl = rv.lower()
    if "expert panel" in rvl:
        score = cfg["clinvar"]["review_score_map"]["expert_panel"]
    elif "multiple submitter" in rvl:
        score = cfg["clinvar"]["review_score_map"]["multiple_submitters_no_conflicts"]
    elif "single submitter" in rvl:
        score = cfg["clinvar"]["review_score_map"]["single_submitter"]
    else:
        score = cfg["clinvar"]["review_score_map"]["other"]
    return ref_aa, int(pos_str), alt_aa, label, score


def build_nonbrca_highconf(cfg, out_dir: Path):
    raw = input_path(cfg, "clinvar_raw")
    genes = [g for g in cfg["cohorts"]["hrd_panel"] if g not in cfg["cohorts"]["brca_genes"]]
    out_rows = {g: [] for g in genes}
    with gzip.open(raw, "rt") as fh:
        fh.readline()
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 26:
                continue
            gene = parts[4]
            if gene not in out_rows or parts[1] != cfg["clinvar"]["accepted_variant_type"]:
                continue
            rec = {
                "Name": parts[2],
                "Type": parts[1],
                "ClinicalSignificance": parts[6],
                "ReviewStatus": parts[24],
            }
            parsed = classify_clinvar(rec, cfg)
            if parsed is None:
                continue
            ref_aa, pos, alt_aa, label, score = parsed
            if score < cfg["clinvar"]["highconf_min_review_score"] or label not in (
                "Pathogenic",
                "Benign",
            ):
                continue
            out_rows[gene].append(
                {
                    "Gene": gene,
                    "AA_Change": f"p.{ref_aa}{pos}{alt_aa}",
                    "_ref_aa": ref_aa,
                    "_pos": pos,
                    "_alt_aa": alt_aa,
                    "Label": label,
                    "ClinicalSignificance": parts[6],
                    "Review_score": score,
                    "ReviewStatus": parts[24],
                    "Chromosome": parts[18],
                    "Position": parts[19],
                    "AlleleID": parts[0].lstrip("#"),
                    "Name_full": parts[2],
                }
            )
    expected = cfg["cohorts"].get("nonbrca_expected_counts", {})
    for g in genes:
        rows = out_rows[g]
        if expected and len(rows) != int(expected.get(g, len(rows))):
            raise SystemExit(f"ERROR: {g} highconf count {len(rows)} != expected {expected.get(g)}")
        p = out_dir / f"clinvar_{g}_highconf.csv"
        with p.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        print(f"{g}: highconf rows {len(rows)} -> {p.name}")


def build_initial_cohort(cfg, out_dir: Path):
    src = input_path(cfg, "initial_cleaned_missense")
    mut_src = input_path(cfg, "initial_mutations_input")
    if not src.is_file():
        raise SystemExit(f"ERROR: missing frozen initial cohort table: {src}")
    if not mut_src.is_file():
        raise SystemExit(f"ERROR: missing frozen initial mutation list: {mut_src}")
    # Corrected mutation list: 222 rows include synonymous entries and 6 duplicates; canonical 172 are
    # non-synonymous unique (Gene, Mutation, Position) in file order. DDG/Class values come from the
    # 172-row frozen cleaned table by row alignment (verified identical order/values).
    m = pd.read_csv(mut_src)
    m = (
        m[m["Ref_AA"] != m["Mut_AA"]]
        .drop_duplicates(["Gene", "Mutation", "Position"])
        .reset_index(drop=True)
    )
    c = pd.read_csv(src)
    if len(m) != 172 or len(c) != 172:
        raise SystemExit(
            f"ERROR: initial mutation list after filtering {len(m)} / cleaned {len(c)} != 172"
        )
    if not (m["Gene"].values == c["Gene"].values).all():
        raise SystemExit("ERROR: initial mutation list and cleaned table gene order mismatch")
    d = c.copy()
    d["Mutation"] = m["Mutation"].values
    d["Position"] = m["Position"].values
    dom_rules = cfg["foldx"]["initial_cohort_domains"]
    ddg_thr = cfg["foldx"]["ddg_category_thresholds"]

    def cat(x):
        if x > float(ddg_thr["high_destable"]):
            return "High_destable"
        if x > float(ddg_thr["moderate_destable"]):
            return "Moderate_destable"
        if x > float(ddg_thr["neutral"]):
            return "Neutral"
        return "Stable"

    out = pd.DataFrame(
        {
            "Gene": d["Gene"],
            "Mutation": d["Mutation"],
            "Position": d["Position"],
            "Domain": d["Domain"],
            "DDG_Precise": d["DDG_Precise"],
            "Original_Class": d["Original_Class"],
            "DDG_category": d["DDG_Precise"].map(cat),
            "Domain_importance": d["Domain"].map(
                lambda x: dom_rules.get(x, dom_rules["Other"])["importance"]
            ),
            "In_functional_domain": d["Domain"].map(
                lambda x: dom_rules.get(x, dom_rules["Other"])["in_domain"]
            ),
            "outcome": d["Original_Class"].map(
                lambda x: 1 if str(x) in ("Pathogenic", "Likely Pathogenic") else 0
            ),
        }
    )
    if len(out) != int(cfg["cohorts"]["initial_cohort_expected_n"]):
        raise SystemExit(
            f"ERROR: initial cohort rows {len(out)} != {cfg['cohorts']['initial_cohort_expected_n']}"
        )
    p = out_dir / "features_172_variants.csv"
    out.to_csv(p, index=False)
    print(
        f"initial cohort: {len(out)} rows, domain counts {out.Domain.value_counts().to_dict()} -> {p.name}"
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    add_config_argument(ap)
    args = ap.parse_args()
    cfg = load_config(args.config)
    out_dir = output_path(cfg, "processed")
    out_dir.mkdir(parents=True, exist_ok=True)
    brca = input_path(cfg, "clinvar_brca_highconf")
    if not brca.is_file():
        raise SystemExit(f"ERROR: frozen BRCA high-confidence input missing: {brca}")
    b = pd.read_csv(brca)
    if len(b) != int(cfg["cohorts"]["brca_highconf_expected_n"]):
        raise SystemExit(
            f"ERROR: BRCA highconf rows {len(b)} != {cfg['cohorts']['brca_highconf_expected_n']}"
        )
    print(f"verified frozen BRCA highconf: {len(b)} rows ({brca})")
    build_nonbrca_highconf(cfg, out_dir)
    build_initial_cohort(cfg, out_dir)


if __name__ == "__main__":
    main()
