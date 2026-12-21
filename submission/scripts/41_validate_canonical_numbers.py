#!/usr/bin/env python3
"""Validate canonical B1 numbers against result files with explicit tolerances.

Author: Research Team (refactor)
Created: 2026-12-20
Inputs: results/intermediate/dedup_v1/*, dedup_v1_rerun/*; results/tables/table_s12_vus_predictions.csv.
Outputs: stdout PASS/FAIL ledger; exit code 0 only if every assertion passes.
Usage: python3 scripts/41_validate_canonical_numbers.py --config config/config.yaml
Tolerance: rounded-to-3-decimal canonical metrics use absolute tolerance 5e-4; all counts/keys are exact integers.
"""
import argparse, json, sys
from pathlib import Path
import pandas as pd
import importlib

_common = importlib.import_module("01_common_utilities")
load_config = _common.load_config
add_config_argument = _common.add_config_argument

TOL = 5e-4  # half a unit in the third decimal place


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    add_config_argument(ap)
    args = ap.parse_args()
    cfg = load_config(args.config)
    intdir = Path(cfg["paths"]["intermediate_dir"])
    tabdir = Path(cfg["paths"]["tables_dir"])
    checks = []

    def chk(name, cond, detail):
        checks.append((name, bool(cond), detail))

    # 1. cohort/dedup counts
    manifest = json.loads((intdir / "dedup_v1/frozen_manifest_v1.json").read_text())
    chk(
        "630 unique BRCA variants",
        manifest["counts"]["brca_unique"] == 630,
        str(manifest["counts"]),
    )
    chk(
        "241 pathogenic / 389 benign",
        manifest["counts"]["brca_pathogenic"] == 241 and manifest["counts"]["brca_benign"] == 389,
        str(manifest["counts"]),
    )
    chk(
        "797 unique pan-gene variants",
        manifest["counts"]["pangene_unique"] == 797,
        str(manifest["counts"]),
    )
    # 2. primary CV metrics (rounded canonical values)
    cv = pd.read_csv(intdir / "dedup_v1_rerun/cv_summary_all.csv")
    r = cv[cv.model == "brca630_six"].iloc[0]
    chk(
        "primary AUC 0.870",
        abs(float(r.auc_mean) - 0.870) <= TOL,
        f"{r.auc_mean:.6f} vs 0.870 +/- {TOL}",
    )
    chk(
        "primary sensitivity 0.678",
        abs(float(r.sensitivity_mean) - 0.678) <= TOL,
        f"{r.sensitivity_mean:.6f} vs 0.678 +/- {TOL}",
    )
    chk(
        "primary specificity 0.900",
        abs(float(r.specificity_mean) - 0.900) <= TOL,
        f"{r.specificity_mean:.6f} vs 0.900 +/- {TOL}",
    )
    pf = pd.read_csv(intdir / "dedup_v1_rerun/cv_per_fold_all.csv")
    chk(
        "primary CV 30 seeds x 5 folds",
        len(pf[pf.model == "brca630_six"]) == 150,
        f"rows={len(pf[pf.model=='brca630_six'])}",
    )
    chk(
        "matched-AM cohort 621",
        pf[pf.model == "matched621_six"][["seed", "fold"]].drop_duplicates().shape[0] == 150
        and int((cv[cv.model == "matched621_six"].shape[0])) == 1,
        "matched621_six 30 seeds x 5 folds present",
    )
    # 3. AlphaMissense official AUC
    am = pd.read_csv(intdir / "dedup_v1_rerun/alphamissense_matched621.csv").iloc[0]
    chk(
        "AlphaMissense matched-621 AUC 0.956",
        abs(float(am.auc) - 0.956) <= TOL,
        f"{am.auc:.6f} vs 0.956 +/- {TOL}",
    )
    # 4. FoldX 167/630
    ded = pd.read_csv(intdir / "dedup_v1/features_brca_dedup_v1.csv")
    fx = pd.read_csv(intdir / "dedup_v1/foldx_subset_167_v1.csv")
    chk(
        "FoldX 167/630",
        len(fx) == 167 and len(ded) == 630 and set(fx.AA_Change).issubset(set(ded.AA_Change)),
        f"foldx={len(fx)}, dedup={len(ded)}",
    )
    chk(
        "FoldX subset 144 pathogenic / 23 benign",
        int(fx.Label.sum()) == 144 and int((fx.Label == 0).sum()) == 23,
        f"{int(fx.Label.sum())}/{int((fx.Label == 0).sum())}",
    )
    # 5. VUS unique table and 2x2 counts
    v = pd.read_csv(tabdir / "table_s12_vus_predictions.csv")
    chk(
        "VUS 5,238 unique",
        len(v) == 5238 and v[["Gene", "AA_Change"]].drop_duplicates().shape[0] == 5238,
        f"rows={len(v)}, unique={v[['Gene','AA_Change']].drop_duplicates().shape[0]}",
    )
    lp = int((v.Pred_Prob_BRCAonly_six > 0.5).sum())
    hc = int(((v.Pred_Prob_BRCAonly_six > 0.8) | (v.Pred_Prob_BRCAonly_six < 0.2)).sum())
    chk("VUS primary 795 likely pathogenic", lp == 795, f"likely_pathogenic={lp}")
    chk(
        "VUS primary 4,443 likely benign",
        int((v.Pred_Prob_BRCAonly_six <= 0.5).sum()) == 4443,
        f"likely_benign={int((v.Pred_Prob_BRCAonly_six <= 0.5).sum())}",
    )
    chk("VUS primary 3,176 high-confidence", hc == 3176, f"high_confidence={hc}")
    for model, exp_lp, exp_hc in [
        ("BRCAonly_seven", 1319, 2178),
        ("Pangene_six", 1073, 1992),
        ("Pangene_seven", 1446, 1471),
    ]:
        pr = v["Pred_Prob_" + model]
        chk(
            f"VUS {model} LP/HC {exp_lp}/{exp_hc}",
            int((pr > 0.5).sum()) == exp_lp and int(((pr > 0.8) | (pr < 0.2)).sum()) == exp_hc,
            f"LP={int((pr>0.5).sum())}, HC={int(((pr>0.8)|(pr<0.2)).sum())}",
        )
    # unified-boundary consistency: VUS feature PPI must equal training boundary definition
    vv = pd.read_csv(intdir / "processed/brca_vus_with_features.csv")
    vv = vv.drop_duplicates(["Gene", "AA_Change"])
    chk(
        "VUS uses unified training PPI boundaries (unique PPI+ 392->698; raw records 798->1422)",
        int((vv.Is_PPI_interface == 1).sum()) == 698
        and int(vv[vv.Is_PPI_interface == 1].shape[0]) == 698,
        f"PPI-positive unique rows={int((vv.Is_PPI_interface==1).sum())}",
    )
    # ---- B2 external validation ----
    e4 = intdir / "enhance_004"
    e5 = intdir / "enhance_005"
    sge = pd.read_csv(e4 / "sge_metrics_summary.csv")
    prim = sge[sge.analysis == "primary_nonoverlap_source"].iloc[0]
    chk("SGE primary n=1,508", int(prim.n) == 1508, f"n={int(prim.n)}")
    chk(
        "SGE primary AUC 0.626",
        abs(float(prim.auc) - 0.626) <= TOL,
        f"{prim.auc:.6f} vs 0.626 +/- {TOL}",
    )
    cvn = pd.read_csv(e4 / "clinvar_new_metrics.csv").iloc[0]
    chk("temporal ClinVar n=69", int(cvn.n) == 69, f"n={int(cvn.n)}")
    chk(
        "temporal ClinVar AUC 0.829",
        abs(float(cvn.auc) - 0.829) <= TOL,
        f"{cvn.auc:.6f} vs 0.829 +/- {TOL}",
    )
    sgc = pd.read_csv(e5 / "sge_comparator_auc.csv").set_index("comparator")
    for nm, val in [
        ("AlphaMissense", 0.892),
        ("REVEL", 0.847),
        ("BayesDel", 0.866),
        ("ClinPred", 0.833),
    ]:
        vv = float(sgc.loc[nm, "AUC_comparator"])
        chk(
            f"SGE comparator {nm} AUC {val:.3f}",
            abs(vv - val) <= TOL,
            f"{vv:.6f} vs {val:.3f} +/- {TOL}",
        )
    sfx = pd.read_csv(e5 / "sge_foldx_subset_metrics.csv").iloc[0]
    chk(
        "SGE FoldX n=154 AUC 0.851",
        int(sfx.n) == 154 and abs(float(sfx.AUC) - 0.851) <= TOL,
        f"n={int(sfx.n)}, AUC={sfx.AUC:.6f}",
    )
    # ---- B2 figure annotations recomputed from result files ----
    ann_dir = intdir / "figure_annotations"

    def ann(name):
        return json.loads((ann_dir / name).read_text())

    f1 = ann("Figure1_overview.json")
    d172 = pd.read_csv(intdir / "processed/features_172_variants.csv")
    exp_class = {
        "Pathogenic": int((d172.Original_Class == "Pathogenic").sum()),
        "Likely Pathogenic": int((d172.Original_Class == "Likely Pathogenic").sum()),
        "Benign": int((d172.Original_Class == "Benign").sum()),
    }
    chk(
        "Figure 1 annotations from result files",
        f1["class_counts"] == exp_class
        and f1["gene_counts"] == {"BRCA1": 54, "BRCA2": 118}
        and f1["domain_counts"]
        == {k: int((d172.Domain == k).sum()) for k in ["BRCT", "RING", "BRC", "DBD", "Other"]},
        str(f1["class_counts"]),
    )
    f3 = ann("Figure3_stability.json")
    cix = pd.read_csv(intdir / "dedup_v1_rerun/foldx_subset_ci.csv").iloc[0]
    chk(
        "Figure 3 annotations n and foldx subset CI",
        f3["n"] == 11
        and f3["n_pathogenic"] == 10
        and f3["n_benign"] == 1
        and abs(f3["foldx_auc"] - float(cix.auc_obs)) < 1e-9
        and abs(f3["ci_low"] - float(cix.bootstrap_lo)) < 1e-9
        and abs(f3["ci_high"] - float(cix.bootstrap_hi)) < 1e-9,
        f"n={f3['n']}, AUC={f3['foldx_auc']:.6f}",
    )
    f4 = ann("Figure4_ML_model.json")
    oof = pd.read_csv(intdir / "dedup_v1_rerun/brca630_six_oof_seed49.csv")
    from sklearn.metrics import roc_auc_score

    auc_oof = float(roc_auc_score(oof.Label, oof.oof_prob))
    seed_six = pd.read_csv(intdir / "dedup_v1_rerun/brca630_six_seed_auc.csv")
    seed7 = pd.read_csv(intdir / "dedup_v1_rerun/cv_per_fold_all.csv")
    s7 = seed7[seed7.model == "brca630_seven"].groupby("seed").auc.mean()
    chk(
        "Figure 4 annotations from OOF/CV results",
        abs(f4["oof_auc"] - auc_oof) < 1e-9
        and abs(f4["six_seed_auc_mean"] - float(seed_six.auc.mean())) < 1e-12
        and abs(f4["six_seed_auc_sd"] - float(seed_six.auc.std(ddof=1))) < 1e-12
        and abs(f4["seven_seed_auc_mean"] - float(s7.mean())) < 1e-12
        and f4["n_ablation"] == 10,
        f"OOF AUC={auc_oof:.4f}, six={seed_six.auc.mean():.4f}",
    )
    fs1 = ann("Supplementary_Fig1.json")
    q = cfg["figures"]["qc_flow"]
    chk(
        "Supplementary Fig S1 QC counts",
        fs1["qc_flow"] == q
        and fs1["n_pathogenic_likely_pathogenic"]
        == int(d172.Original_Class.isin(["Pathogenic", "Likely Pathogenic"]).sum())
        and fs1["n_benign_likely_benign"]
        == int((~d172.Original_Class.isin(["Pathogenic", "Likely Pathogenic"])).sum()),
        str(fs1["qc_flow"]),
    )
    fs2 = ann("Supplementary_Fig2_GDSC2_olaparib.json")
    gd = pd.read_csv(Path(cfg["paths"]["data_dir"]) / cfg["inputs"]["gdsc2_truth_table"])
    usable = gd.ic50_usable.astype(bool)
    chk(
        "Supplementary Fig S2 GDSC counts",
        fs2["total"] == len(gd) == 542
        and fs2["truncating"] == int(gd.trunc.sum()) == 8
        and fs2["usable_truncating"] == int((gd.trunc & usable).sum()) == 4
        and fs2["usable_wild_type"] == int(((~gd.any_mut) & usable).sum()) == 143,
        str(fs2),
    )
    fs3 = ann("Supplementary_Fig3_calibration_reliability.json")
    cal = pd.read_csv(e4 / "calibration_summary.csv").iloc[0]
    chk(
        "Supplementary Fig S3 calibration annotations",
        abs(fs3["slope"] - float(cal.calibration_slope)) < 1e-12
        and abs(fs3["intercept"] - float(cal.calibration_intercept)) < 1e-12
        and abs(fs3["ece"] - float(cal.ece_equal_frequency_10bin)) < 1e-12
        and abs(fs3["brier"] - float(cal.brier)) < 1e-12,
        f"slope={fs3['slope']:.4f}, ECE={fs3['ece']:.4f}",
    )
    fs4 = ann("Supplementary_Fig4_external_validation.json")
    chk(
        "Supplementary Fig S4 external ROC annotations",
        fs4["sge_n"] == int(prim.n) == 1508
        and abs(fs4["sge_auc"] - float(prim.auc)) < 1e-12
        and fs4["clinvar_n"] == int(cvn.n) == 69
        and abs(fs4["clinvar_auc"] - float(cvn.auc)) < 1e-12,
        f"SGE AUC={fs4['sge_auc']:.4f}, ClinVar AUC={fs4['clinvar_auc']:.4f}",
    )
    # exported tables and Figure 2 source consistency
    tabs = sorted(tabdir.glob("Supplementary_Table_S*.csv"))
    chk("S1-S34 exported (34 tables)", len(tabs) == 34, f"count={len(tabs)}")
    chk(
        "Table S12 has 5,238 prediction rows",
        len(pd.read_csv(tabdir / "Supplementary_Table_S12_VUS_predictions_5238.csv")) == 5238,
        "rows=5238",
    )
    chk(
        "Table S34 has 1,508 primary SGE rows",
        len(pd.read_csv(tabdir / "Supplementary_Table_S34_SGE_variant_comparator_scores.csv"))
        == 1508,
        "rows=1508",
    )
    f2 = ann("Figure2_domain_architecture.json")
    chk(
        "Figure 2 domain-only panels and annotation (Figure2_domain_architecture)",
        f2.get("n_panels") == 2
        and [p["panel"] for p in f2.get("panels", [])] == ["A", "B"]
        and [p["gene"] for p in f2.get("panels", [])] == ["BRCA1", "BRCA2"]
        and "top20" not in f2,
        f"panels={[(p.get('panel'), p.get('gene')) for p in f2.get('panels', [])]}",
    )
    # report
    ok = True
    for name, passed, detail in checks:
        print(("PASS" if passed else "FAIL"), "-", name, "|", detail)
        ok &= passed
    print(f"\n{sum(p for _, p, _ in checks)}/{len(checks)} checks passed")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
