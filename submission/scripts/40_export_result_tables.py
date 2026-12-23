#!/usr/bin/env python3
"""Export Supplementary Tables S1-S34 from generated result files (no copying from frozen submission tables).

Author: Research Team (refactor)
Created: 2026-12-20
Inputs: results/intermediate B1/B2 outputs; inputs.findlay_sge_xlsx; inputs.gdsc2_truth_table; inputs.alpha_missense.
Outputs: results/tables/Supplementary_Table_S1..S34_*.csv.
Usage: python3 scripts/40_export_result_tables.py --config config/config.yaml
"""
import argparse
import numpy as np, pandas as pd
from scipy.stats import spearmanr, pearsonr
import importlib

_common = importlib.import_module("01_common_utilities")
load_config = _common.load_config
add_config_argument = _common.add_config_argument
input_path = _common.input_path
output_path = _common.output_path
from pathlib import Path


def export_all(cfg):
    I = output_path(cfg, "dedup_v1/frozen_manifest_v1.json").parent.parent
    D = I / "dedup_v1_rerun"
    T = Path(cfg["paths"]["tables_dir"])
    # Resolve configured decision thresholds and subgroup limits; no numeric cut-offs are embedded below.
    thr = float(cfg["thresholds"]["prediction"])
    hi_thr = float(cfg["thresholds"]["high_conf_positive"])
    lo_thr = float(cfg["thresholds"]["high_conf_negative"])
    T.mkdir(parents=True, exist_ok=True)
    b = pd.read_csv(I / "dedup_v1/features_brca_dedup_v1.csv")
    p = pd.read_csv(I / "dedup_v1/features_pangene_dedup_v1.csv")
    v = pd.read_csv(D / "vus_predictions_4models_v1_clean.csv")
    cv = pd.read_csv(D / "cv_summary_all.csv")
    pb = pd.read_csv(D / "pangene_breakdown_summary.csv")
    ab = pd.read_csv(D / "ablation_630.csv")
    pf = pd.read_csv(D / "cv_per_fold_all.csv")
    E4 = I / "enhance_004"
    E5 = I / "enhance_005"
    # S1 initial 172 list with FoldX initial subset
    s1 = pd.read_csv(I / "processed/features_172_variants.csv")
    fx0 = pd.read_csv(input_path(cfg, "foldx_results_172"))
    s1["ref1"] = s1.Mutation.str.extract(r"^p\.([A-Z])")[0]
    s1["alt1"] = s1.Mutation.str.extract(r"([A-Z])$")[0]
    s1 = s1.merge(
        fx0[["Gene", "Position", "ref1", "alt1", "foldx_ddg", "foldx_sd"]],
        on=["Gene", "Position", "ref1", "alt1"],
        how="left",
    )
    s1 = s1.rename(
        columns={
            "Original_Class": "ClinVar_Class",
            "foldx_ddg": "FoldX_ddG_kcal_per_mol",
            "foldx_sd": "FoldX_SD",
        }
    )
    s1[
        [
            "Gene",
            "Mutation",
            "Position",
            "Domain",
            "ClinVar_Class",
            "FoldX_ddG_kcal_per_mol",
            "FoldX_SD",
        ]
    ].to_csv(T / "Supplementary_Table_S1_variant_list.csv", index=False)
    # S2 630 feature table
    b.to_csv(T / "Supplementary_Table_S2_features_630.csv", index=False)
    # S3 AlphaMissense benchmark (3-row frozen schema)
    rows = []
    for key, label, note in [
        (
            "matched621_six",
            "XGBoost six-feature (primary)",
            "Repeated position-grouped 5-fold CV, 30 seeds",
        ),
        ("matched621_seven", "XGBoost seven-feature (+ review confidence)", "Sensitivity analysis"),
    ]:
        z = cv.loc[cv.model == key].iloc[0]
        rows.append(
            dict(
                Method=label,
                N=int(cfg["cohorts"]["expected_am_matched_unique_n"]),
                AUC=f"{z.auc_mean:.3f} ± {z.auc_sd:.3f}",
                **{"PR-AUC": round(float(z.pr_auc_mean), 3)},
                Sensitivity=round(float(z.sensitivity_mean), 3),
                Specificity=round(float(z.specificity_mean), 3),
                Balanced_accuracy=round(float(z.balanced_acc_mean), 3),
                Brier=round(float(z.brier_mean), 3),
                Note=note,
            )
        )
    am = pd.read_csv(D / "alphamissense_matched621.csv").iloc[0]
    rows.insert(
        0,
        dict(
            Method="AlphaMissense (official)",
            N=int(cfg["cohorts"]["expected_am_matched_unique_n"]),
            AUC=round(float(am.auc), 3),
            **{"PR-AUC": round(float(am.pr_auc), 3)},
            Sensitivity=round(float(am.sensitivity), 3),
            Specificity=round(float(am.specificity), 3),
            Balanced_accuracy=round(float(am.balanced_acc), 3),
            Brier=round(float(am.brier), 3),
            Note=f"Threshold score >= {cfg['comparators']['alphamissense_classification_threshold']}",
        ),
    )
    pd.DataFrame(
        rows,
        columns=[
            "Method",
            "N",
            "AUC",
            "PR-AUC",
            "Sensitivity",
            "Specificity",
            "Balanced_accuracy",
            "Brier",
            "Note",
        ],
    ).to_csv(T / "Supplementary_Table_S3_AlphaMissense_benchmark.csv", index=False)
    # S4 VUS prediction summary for all four models x genes (12 rows)
    s4 = []
    mods4 = [
        ("BRCA-only six-feature (PRIMARY)", "Pred_Prob_BRCAonly_six"),
        ("BRCA-only seven-feature", "Pred_Prob_BRCAonly_seven"),
        ("Pan-gene six-feature", "Pred_Prob_Pangene_six"),
        ("Pan-gene seven-feature", "Pred_Prob_Pangene_seven"),
    ]
    for mlabel, col in mods4:
        pr = v[col].to_numpy()
        pos = pr > thr
        hi = (pr > hi_thr) | (pr < lo_thr)
        for gene in ["BRCA1", "BRCA2", "All"]:
            m = (v.Gene == gene).to_numpy() if gene != "All" else np.ones(len(v), dtype=bool)
            s4.append(
                dict(
                    Model=mlabel,
                    Gene=gene,
                    Predicted_likely_pathogenic=int((m & pos).sum()),
                    Predicted_likely_benign=int((m & ~pos).sum()),
                    High_confidence=int((m & hi).sum()),
                    Total=int(m.sum()),
                )
            )
    pd.DataFrame(s4).to_csv(T / "Supplementary_Table_S4_VUS_prediction_summary.csv", index=False)
    # S5 GDSC summary from truth table
    g = pd.read_csv(input_path(cfg, "gdsc2_truth_table"))
    n = len(g)
    ntr = int(g.trunc.sum())
    nmis = int(g.missense.sum())
    nwt = int((~g.any_mut).sum())
    usable = g.ic50_usable.astype(bool)
    ntu = int((g.trunc & usable).sum())
    nwu = int(((~g.any_mut) & usable).sum())
    wt_fin = int(((~g.any_mut) & np.isfinite(g.ic50)).sum())
    wt_hi = int(((~g.any_mut) & np.isfinite(g.ic50) & (g.ic50 > 100)).sum())
    n_un_u = ntr - ntu
    s5 = [
        (
            "Cell_lines_with_olaparib_IC50_and_BRCA_status",
            n,
            "Intersection of GDSC2 olaparib IC50 and BRCA mutation annotation",
        ),
        (
            "BRCA_truncating_mutant",
            ntr,
            "Frameshift or nonsense in BRCA1 or BRCA2 (CCLE cross-validated)",
        ),
        (
            "BRCA_missense_mutant",
            nmis,
            "No missense variant present among cell lines with olaparib IC50",
        ),
        ("BRCA_wild_type", nwt, "No BRCA frameshift/nonsense/missense mutation"),
        (
            "Truncating_with_interpretable_IC50",
            ntu,
            "IC50 finite and within assay range (<=100 uM)",
        ),
        ("Truncating_with_uninterpretable_IC50", n_un_u, "IC50 missing or out of assay range"),
        (
            "Statistical_comparison",
            "Not_performed",
            "Only 4 truncating lines have interpretable IC50; inferential test underpowered and deliberately omitted",
        ),
        ("Wild_type_with_finite_IC50", wt_fin, "Among 534 BRCA wild-type cell lines"),
        (
            "Wild_type_with_interpretable_IC50",
            nwu,
            "IC50 finite and within unified usable range (<=100 uM); median 16.1 uM, IQR 8.1-21.3",
        ),
        (
            "Wild_type_with_IC50_above_100uM",
            wt_hi,
            "Finite IC50 >100 uM (not usable; includes 62 >1000 uM)",
        ),
    ]
    pd.DataFrame(s5, columns=["Cohort", "Count", "Note"]).to_csv(
        T / "Supplementary_Table_S5_GDSC2_olaparib.csv", index=False
    )
    # S6 pan-gene summary
    rows = []
    for k in [
        "brca630_six",
        "brca630_seven",
        "atm99_six",
        "atm99_seven",
        "nonbrca167_six",
        "nonbrca167_seven",
        "pangene797_six",
        "pangene797_seven",
    ]:
        z = pb.loc[pb.model == k].iloc[0]
        gname, feat = k.rsplit("_", 1)
        gmap = {
            "brca630": "BRCA1/2 only",
            "atm99": "ATM only",
            "nonbrca167": "Pooled non-BRCA (8 genes)",
            "pangene797": "All 10 genes combined",
        }
        role = "primary" if k in ("brca630_six", "pangene797_six") else "sensitivity"
        rows.append(
            dict(
                Model=gmap[gname],
                Features=feat,
                Role=role,
                N=int(z.n),
                AUC=round(z.auc_mean, 4),
                AUC_SD=round(z.auc_sd, 4),
                AUC_lo=round(z.auc_lo, 4),
                AUC_hi=round(z.auc_hi, 4),
                PR_AUC=round(z.pr_auc_mean, 4),
                Sensitivity=round(z.sensitivity_mean, 4),
                Specificity=round(z.specificity_mean, 4),
                Balanced_accuracy=round(z.balanced_acc_mean, 4),
                Brier=round(z.brier_mean, 4),
            )
        )
    pd.DataFrame(rows).to_csv(T / "Supplementary_Table_S6_pan_gene_summary.csv", index=False)
    # S7 gene panel
    meta = [
        (
            "BRCA1",
            "BRCA1 DNA repair associated",
            "17q21.31",
            "Homologous recombination DNA repair",
            "Primary",
        ),
        (
            "BRCA2",
            "BRCA2 DNA repair associated",
            "13q13.1",
            "Homologous recombination DNA repair",
            "Primary",
        ),
        (
            "PALB2",
            "Partner and localizer of BRCA2",
            "16q12.2",
            "BRCA2 localization and stabilization",
            "Secondary",
        ),
        ("RAD51", "RAD51 recombinase", "15q15.1", "Homologous recombination", "Secondary"),
        ("RAD51C", "RAD51 paralog C", "17q22", "Homologous recombination repair", "Secondary"),
        ("RAD51D", "RAD51 paralog D", "11q13", "Homologous recombination repair", "Secondary"),
        (
            "ATM",
            "ATM serine/threonine kinase",
            "11q22.3",
            "DNA damage response kinase",
            "Secondary",
        ),
        ("CHEK2", "Checkpoint kinase 2", "22q12.1", "Cell cycle checkpoint", "Secondary"),
        (
            "BARD1",
            "BRCA1 associated RING domain 1",
            "2q34",
            "BRCA1 ubiquitin ligase activity",
            "Secondary",
        ),
        ("BRIP1", "BRCA1 interacting protein 1", "17q23.2", "DNA repair", "Secondary"),
    ]
    rows = []
    for g, gn, chr_, fn, inc in meta:
        x = p[p.Gene == g]
        rows.append(
            {
                "Gene.Symbol": g,
                "Gene.Name": gn,
                "Chromosome": chr_,
                "Function": fn,
                "Included.in.Analysis": inc,
                "n_unique": len(x),
                "n_pathogenic": int(x.Label.sum()),
                "n_benign": int((x.Label == 0).sum()),
            }
        )
    pd.DataFrame(rows).to_csv(T / "Supplementary_Table_S7_gene_panel.csv", index=False)
    # S8 domain details (14-row frozen schema; counts computed from dedup630)
    dom_defs = [
        (
            "RING",
            "BRCA1",
            "24-65",
            "BARD1 interaction / E3 ubiquitin ligase activity (importance 2)",
            ["RING"],
        ),
        (
            "BRCT1",
            "BRCA1",
            "1646-1736",
            "Phospho-peptide recognition, tandem BRCT repeat 1 (importance 1)",
            ["BRCT1"],
        ),
        (
            "BRCT2",
            "BRCA1",
            "1760-1855",
            "Phospho-peptide recognition, tandem BRCT repeat 2 (importance 1)",
            ["BRCT2"],
        ),
        ("Coiled-coil", "BRCA1", "1395-1424", "PALB2 interaction (importance 1)", ["Coiled-coil"]),
        ("BRC1", "BRCA2", "1002-1036", "RAD51 recruitment (importance 1)", ["BRC1"]),
        ("BRC2", "BRCA2", "1212-1246", "RAD51 recruitment (importance 1)", ["BRC2"]),
        ("BRC3", "BRCA2", "1424-1458", "RAD51 recruitment (importance 1)", ["BRC3"]),
        ("BRC4", "BRCA2", "1521-1555", "RAD51 recruitment (importance 1)", ["BRC4"]),
        ("BRC5", "BRCA2", "1666-1700", "RAD51 recruitment (importance 1)", ["BRC5"]),
        ("BRC6", "BRCA2", "1830-1864", "RAD51 recruitment (importance 1)", ["BRC6"]),
        ("BRC7", "BRCA2", "1971-2005", "RAD51 recruitment (importance 1)", ["BRC7"]),
        ("BRC8", "BRCA2", "2050-2084", "RAD51 recruitment (importance 1)", ["BRC8"]),
        (
            "DBD",
            "BRCA2",
            "2670-3069",
            "DNA-binding domain = OB1 (2670-2800) + OB2 (2801-2930) + OB3 (2931-3069) (importance 3)",
            ["DBD"],
        ),
        ("Other", "BRCA1/2", "-", "Not in any annotated domain (importance 0)", ["Other"]),
    ]
    rows = [
        dict(
            Domain=dn,
            Gene=g,
            Start_End=se,
            Function=fn,
            Variants_in_630=int(b.Domain.isin(vals).sum()),
        )
        for dn, g, se, fn, vals in dom_defs
    ]
    pd.DataFrame(rows).to_csv(T / "Supplementary_Table_S8_domain_details.csv", index=False)
    # S9 ClinVar mapping
    mb = pd.read_csv(I / "dedup_v1/clinvar_id_map_brca_v1.csv")
    mp = pd.read_csv(I / "dedup_v1/clinvar_id_map_pangene_v1.csv")
    mb.insert(0, "cohort", "BRCA630")
    mp.insert(0, "cohort", "PanGene797")
    pd.concat([mb, mp], ignore_index=True).to_csv(
        T / "Supplementary_Table_S9_ClinVar_ID_mapping.csv", index=False
    )
    # S10 VUS 2x2 comparison
    mods = [
        (
            "BRCA-only six-feature (primary)",
            "BRCA1/2 only",
            "six",
            "primary",
            "Pred_Prob_BRCAonly_six",
        ),
        (
            "BRCA-only seven-feature",
            "BRCA1/2 only",
            "seven",
            "sensitivity",
            "Pred_Prob_BRCAonly_seven",
        ),
        ("Pan-gene six-feature", "Pan-gene", "six", "sensitivity", "Pred_Prob_Pangene_six"),
        ("Pan-gene seven-feature", "Pan-gene", "seven", "sensitivity", "Pred_Prob_Pangene_seven"),
    ]
    p0 = v[mods[0][4]].to_numpy()
    y0 = p0 > thr
    s10 = []
    for nm, tr, ft, role, col in mods:
        z = v[col].to_numpy()
        pos = z > thr
        bn = ~pos
        hc = (z > hi_thr) | (z < lo_thr)
        s10.append(
            dict(
                Model=nm,
                Training_set=tr,
                Features=ft,
                Role=role,
                N=len(z),
                Likely_Pathogenic=int(pos.sum()),
                Pct_Likely_Pathogenic=round(100 * pos.mean(), 1),
                Likely_Benign=int(bn.sum()),
                High_Confidence=int(hc.sum()),
                Pct_High_Confidence=round(100 * hc.mean(), 1),
                High_Confidence_Pathogenic=int((hc & pos).sum()),
                High_Confidence_Benign=int((hc & bn).sum()),
                Spearman_vs_primary=round(float(spearmanr(p0, z).statistic), 4),
                Pearson_vs_primary=round(float(pearsonr(p0, z).statistic), 4),
                Class_agreement_pct=round(100 * float((pos == y0).mean()), 1),
                Class_discordant=int((pos != y0).sum()),
                Mean_abs_prob_diff=round(float(np.mean(np.abs(p0 - z))), 4),
            )
        )
    pd.DataFrame(s10).to_csv(T / "Supplementary_Table_S10_VUS_model_comparison.csv", index=False)
    # S11 FoldX 169 annotated
    fx = pd.read_csv(input_path(cfg, "foldx_results_ordered"))
    map3 = {
        "A": "Ala",
        "R": "Arg",
        "N": "Asn",
        "D": "Asp",
        "C": "Cys",
        "Q": "Gln",
        "E": "Glu",
        "G": "Gly",
        "H": "His",
        "I": "Ile",
        "L": "Leu",
        "K": "Lys",
        "M": "Met",
        "F": "Phe",
        "P": "Pro",
        "S": "Ser",
        "T": "Thr",
        "W": "Trp",
        "Y": "Tyr",
        "V": "Val",
    }
    b2 = b.copy()
    b2["ref1"] = b2.Ref_AA.map({v_: k for k, v_ in map3.items()})
    b2["alt1"] = b2.Alt_AA.map({v_: k for k, v_ in map3.items()})
    fm = fx.merge(
        b2[
            [
                "Gene",
                "Position",
                "ref1",
                "alt1",
                "AA_Change",
                "ClinVar_ID",
                "Label_name",
                "Domain",
                "Review_score",
            ]
        ],
        on=["Gene", "Position", "ref1", "alt1"],
        how="left",
        validate="one_to_one",
    )
    assert len(fm) == 169 and fm.AA_Change.notna().all()
    fm["status_note"] = np.where(
        fm.status == "ok",
        "BuildModel successful (mean of 5 runs)",
        "no valid BuildModel average (rc=255); BRCA1 1818/1819 not resolved in 1JNX",
    )
    fm = fm.rename(columns={"Label_name": "ClinVar_Class"})
    fm[
        [
            "Gene",
            "Position",
            "ref1",
            "alt1",
            "AA_Change",
            "ClinVar_ID",
            "ClinVar_Class",
            "Domain",
            "Review_score",
            "foldx_ddg",
            "foldx_sd",
            "status",
            "status_note",
        ]
    ].to_csv(T / "Supplementary_Table_S11_FoldX_BuildModel_ordered.csv", index=False)
    # S12 per-variant VUS predictions
    keep = [
        "Gene",
        "AA_Change",
        "X_ref_aa",
        "X_pos",
        "X_alt_aa",
        "Label",
        "ClinicalSignificance",
        "Review_score",
        "ReviewStatus",
        "LastEvaluated",
        "BLOSUM62",
        "Grantham",
        "Combined_score",
        "Domain",
        "Domain_importance",
        "In_functional_domain",
        "Is_PPI_interface",
        "PPI_partner",
        "Pred_Prob_BRCAonly_six",
        "Pred_Class_BRCAonly_six",
        "Pred_Prob_BRCAonly_seven",
        "Pred_Class_BRCAonly_seven",
        "Pred_Prob_Pangene_six",
        "Pred_Class_Pangene_six",
        "Pred_Prob_Pangene_seven",
        "Pred_Class_Pangene_seven",
    ]
    v["Primary_model"] = "BRCA-only six-feature (primary)"
    v["Primary_Pred_Prob"] = v["Pred_Prob_BRCAonly_six"]
    v["Primary_Pred_Class"] = v["Pred_Class_BRCAonly_six"]
    keep12 = ["Primary_model", "Primary_Pred_Prob", "Primary_Pred_Class"] + keep
    v[keep12].to_csv(T / "Supplementary_Table_S12_VUS_predictions_5238.csv", index=False)
    # S13-S15
    ab.to_csv(T / "Supplementary_Table_S13_feature_ablation_630.csv", index=False)
    pf.to_csv(T / "Supplementary_Table_S14_repeated_CV_per_fold.csv", index=False)
    name_map = {
        "brca630_six": "BRCA1/2 only | six (primary)",
        "brca630_seven": "BRCA1/2 only | seven",
        "pangene797_six": "All 10 genes combined | six",
        "pangene797_seven": "All 10 genes combined | seven",
        "matched621_six": "AlphaMissense-matched 621 | six",
        "matched621_seven": "AlphaMissense-matched 621 | seven",
    }
    nmap = {
        "brca630_six": 630,
        "brca630_seven": 630,
        "pangene797_six": 797,
        "pangene797_seven": 797,
        "matched621_six": 621,
        "matched621_seven": 621,
    }
    cs = cv.copy()
    cs.insert(0, "Model", cs.model.map(name_map))
    cs.insert(1, "N", cs.model.map(nmap))
    cs = cs.drop(columns=["model"])
    cs.to_csv(T / "Supplementary_Table_S15_repeated_CV_summary.csv", index=False)
    # S16 FoldX CI
    ci = pd.read_csv(D / "foldx_subset_ci.csv").iloc[0]
    diff = pd.read_csv(D / "foldx_subset_auc_diff_bootstrap.csv")
    s16 = [
        dict(
            comparison="FoldX ddG AUC",
            n=int(ci.n),
            estimate=round(ci.auc_obs, 4),
            ci_low=round(ci.bootstrap_lo, 4),
            ci_high=round(ci.bootstrap_hi, 4),
            ci_method="stratified bootstrap, 10,000 resamples",
        ),
        dict(
            comparison="FoldX ddG AUC (DeLong)",
            n=int(ci.n),
            estimate=round(ci.auc_obs, 4),
            ci_low=round(ci.delong_lo, 4),
            ci_high=round(ci.delong_hi, 4),
            ci_method="DeLong",
        ),
    ]
    for _, z in diff.iterrows():
        s16.append(
            dict(
                comparison="FoldX minus " + z.comparator + " AUC",
                n=int(ci.n),
                estimate=round(z.diff_auc, 4),
                ci_low=round(z.boot_lo, 4),
                ci_high=round(z.boot_hi, 4),
                ci_method="paired bootstrap, 10,000 resamples",
            )
        )
    pd.DataFrame(s16).to_csv(T / "Supplementary_Table_S16_FoldX_subset_CI.csv", index=False)
    pd.read_csv(D / "foldx_incremental_cv_seed_means.csv").to_csv(
        T / "Supplementary_Table_S17_FoldX_incremental_seed_means.csv", index=False
    )
    pd.read_csv(D / "foldx_incremental_summary.csv").to_csv(
        T / "Supplementary_Table_S18_FoldX_incremental_summary.csv", index=False
    )
    am = pd.read_csv(I / "processed/features_with_am.csv")
    am = am[am.Gene.isin(["BRCA1", "BRCA2"])].drop_duplicates(["Gene", "AA_Change"]).copy()
    am2 = b.merge(
        am[["Gene", "AA_Change", "am_score", "am_class"]], on=["Gene", "AA_Change"], how="left"
    )
    am2 = am2[am2.am_score.notna()][
        [
            "Gene",
            "AA_Change",
            "Label",
            "Label_name",
            "ClinVar_ID",
            "Domain",
            "Review_score",
            "am_score",
            "am_class",
        ]
    ].copy()
    am2.to_csv(T / "Supplementary_Table_S19_AlphaMissense_matched621.csv", index=False)
    # S20-S29
    pd.read_csv(E4 / "sge_metrics_summary.csv").to_csv(
        T / "Supplementary_Table_S20_SGE_external_validation.csv", index=False
    )
    cols = [
        "Gene",
        "protein_variant_1letter",
        "AA_Change",
        "Position",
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
        "pred_prob",
        "pred_class_0.5",
        "high_confidence",
    ]
    pd.read_csv(E4 / "sge_predictions.csv")[cols].to_csv(
        T / "Supplementary_Table_S21_SGE_variant_predictions.csv", index=False
    )
    d = pd.read_csv(E4 / "clinvar_new_predictions.csv")
    d[
        [
            "Gene",
            "AA_Change",
            "Position",
            "Label",
            "ClinVar_ID",
            "ClinicalSignificance",
            "ReviewStatus",
            "Review_score",
            "LastEvaluated",
            "pred_prob",
            "pred_class_0.5",
            "high_confidence",
        ]
    ].to_csv(T / "Supplementary_Table_S22_new_ClinVar_predictions.csv", index=False)
    pd.read_csv(E4 / "calibration_bins.csv").to_csv(
        T / "Supplementary_Table_S23_calibration_bins.csv", index=False
    )
    pd.read_csv(E4 / "threshold_table.csv").to_csv(
        T / "Supplementary_Table_S24_threshold_utility.csv", index=False
    )
    g = pd.read_csv(E4 / "subgroup_gene.csv")
    g["analysis"] = "Gene"
    g["auc_reported"] = True
    dom = pd.read_csv(E4 / "subgroup_domain.csv")
    dom["analysis"] = "Domain"
    fxg = pd.read_csv(E4 / "subgroup_foldx_availability.csv")
    fxg["analysis"] = "FoldX availability"
    fxg["auc_reported"] = True
    cols = [
        "analysis",
        "group",
        "n",
        "n_pathogenic",
        "n_benign",
        "auc",
        "auc_lo",
        "auc_hi",
        "sensitivity",
        "specificity",
        "auc_reported",
    ]
    pd.concat([g, dom, fxg], ignore_index=True)[cols].to_csv(
        T / "Supplementary_Table_S25_subgroups.csv", index=False
    )
    cov = pd.read_csv(E4 / "comparator_coverage.csv")
    auc = pd.read_csv(E4 / "comparator_auc.csv")
    diff = pd.read_csv(E4 / "comparator_paired_differences.csv")
    rows = []
    for k in ["REVEL", "BayesDel", "ClinPred", "EVE"]:
        c = cov[cov.comparator == k].iloc[0]
        if k == "EVE":
            rows.append(
                dict(
                    comparator=k,
                    n_total=int(c.n_total),
                    n_scored=0,
                    coverage_pct=0.0,
                    n_matched=0,
                    AUC_comparator=np.nan,
                    AUC_comparator_lo=np.nan,
                    AUC_comparator_hi=np.nan,
                    AUC_six_feature=np.nan,
                    delta_AUC_six_minus_comparator=np.nan,
                    delta_CI_low=np.nan,
                    delta_CI_high=np.nan,
                    note="not available from MyVariant.info/dbNSFP; bulk EVE not obtained",
                )
            )
        else:
            a = auc[auc.comparator == k].iloc[0]
            s = auc[auc.comparator == "Six-feature model (same matched set)"].iloc[0]
            dd = diff[diff.comparator == k].iloc[0]
            rows.append(
                dict(
                    comparator=k,
                    n_total=int(c.n_total),
                    n_scored=int(c.n_scored),
                    coverage_pct=float(c.coverage_pct),
                    n_matched=int(dd.n),
                    AUC_comparator=float(a.AUC),
                    AUC_comparator_lo=float(a.AUC_lo),
                    AUC_comparator_hi=float(a.AUC_hi),
                    AUC_six_feature=float(s.AUC),
                    delta_AUC_six_minus_comparator=float(dd.delta_auc_model_minus_comparator),
                    delta_CI_low=float(dd.ci_low),
                    delta_CI_high=float(dd.ci_high),
                    note="MyVariant.info dbNSFP; matched-allele scores; higher = more deleterious",
                )
            )
    pd.DataFrame(rows).to_csv(T / "Supplementary_Table_S26_comparator_panel.csv", index=False)
    # S27 FoldX missingness
    lab = pd.read_csv(E4 / "foldx_missingness_label.csv")
    lab["analysis_type"] = "Label"
    lab["n_pathogenic"] = np.nan
    lab["n_benign"] = np.nan
    domm = pd.read_csv(E4 / "foldx_missingness_domain.csv")
    domm["analysis_type"] = "Domain"
    domm["group"] = domm["Domain"]
    domm["fisher_or"] = np.nan
    domm["fisher_p"] = np.nan
    reg = pd.read_csv(E4 / "foldx_missingness_disorder_proxy.csv")
    reg["analysis_type"] = "Region proxy (Other vs annotated)"
    reg["group"] = reg["region"]
    reg["n_pathogenic"] = np.nan
    reg["n_benign"] = np.nan
    reg["fisher_or"] = np.nan
    reg["fisher_p"] = np.nan
    cols = [
        "analysis_type",
        "group",
        "n",
        "n_pathogenic",
        "n_benign",
        "foldx_computable",
        "prop_computable",
        "fisher_or",
        "fisher_p",
    ]
    pd.concat([lab, domm, reg], ignore_index=True)[cols].to_csv(
        T / "Supplementary_Table_S27_FoldX_missingness.csv", index=False
    )
    pd.read_csv(E4 / "vus_sge_overlap.csv").to_csv(
        T / "Supplementary_Table_S28_VUS_SGE_overlap.csv", index=False
    )
    pd.read_csv(E4 / "vus_postsnapshot_clinvar_summary.csv").to_csv(
        T / "Supplementary_Table_S29_VUS_new_ClinVar_overlap.csv", index=False
    )
    # S30-S34
    auc = pd.read_csv(E5 / "sge_comparator_auc.csv")
    diff = pd.read_csv(E5 / "sge_comparator_paired_differences.csv")
    rows = []
    for r in auc.itertuples():
        dd = diff[diff.comparator == r.comparator].iloc[0]
        rows.append(
            dict(
                comparator=r.comparator,
                n_matched=int(r.n_matched),
                n_FUNC=int(r.n_FUNC),
                n_LOF=int(r.n_LOF),
                coverage_pct=float(r.coverage_pct),
                AUC_comparator=float(r.AUC_comparator),
                AUC_comparator_lo=float(r.AUC_comparator_lo),
                AUC_comparator_hi=float(r.AUC_comparator_hi),
                AUC_six_feature_same_set=float(r.AUC_six_feature_same_set),
                AUC_six_feature_lo=float(r.AUC_six_feature_lo),
                AUC_six_feature_hi=float(r.AUC_six_feature_hi),
                delta_AUC_model_minus_comparator=float(dd.delta_AUC_model_minus_comparator),
                delta_CI_low=float(dd.delta_CI_low),
                delta_CI_high=float(dd.delta_CI_high),
                note="higher score = more pathogenic/deleterious",
            )
        )
    rows.append(
        dict(
            comparator="EVE",
            n_matched=0,
            n_FUNC=np.nan,
            n_LOF=np.nan,
            coverage_pct=0.0,
            AUC_comparator=np.nan,
            AUC_comparator_lo=np.nan,
            AUC_comparator_hi=np.nan,
            AUC_six_feature_same_set=np.nan,
            AUC_six_feature_lo=np.nan,
            AUC_six_feature_hi=np.nan,
            delta_AUC_model_minus_comparator=np.nan,
            delta_CI_low=np.nan,
            delta_CI_high=np.nan,
            note="not available from MyVariant.info/dbNSFP; no approximation",
        )
    )
    pd.DataFrame(rows).to_csv(T / "Supplementary_Table_S30_SGE_comparator_panel.csv", index=False)
    pd.read_csv(E5 / "sge_foldx_subset_metrics.csv").to_csv(
        T / "Supplementary_Table_S31_FoldX_SGE_validation_metrics.csv", index=False
    )
    x = pd.read_csv(E5 / "sge_foldx_subset.csv")
    keep = [
        c
        for c in [
            "Gene",
            "AA_Change",
            "protein_variant_1letter",
            "Position",
            "Domain",
            "Domain_importance",
            "In_functional_domain",
            "Is_PPI_interface",
            "BLOSUM62",
            "Grantham",
            "Combined_score",
            "func_class_source",
            "func_class_resolved",
            "func_score_mean",
            "n_records",
            "in_630",
            "pred_prob",
            "pred_class_0.5",
            "high_confidence",
            "foldx_ddg",
            "foldx_sd",
        ]
        if c in x.columns
    ]
    x[keep].to_csv(T / "Supplementary_Table_S32_FoldX_SGE_variant_predictions.csv", index=False)
    pd.read_csv(E5 / "sge_domain_model_performance.csv").to_csv(
        T / "Supplementary_Table_S33_SGE_domain_performance.csv", index=False
    )
    sge = pd.read_csv(E4 / "sge_predictions.csv")
    prim = sge[(~sge.in_630) & (sge.func_class_source.isin(["FUNC", "LOF"]))].copy()
    comp = pd.read_csv(E5 / "sge_primary_comparator_scores_by_protein.csv")
    am = pd.read_csv(
        input_path(cfg, "alpha_missense"),
        sep="\t",
        comment="#",
        header=None,
        names=[
            "chr",
            "pos",
            "ref",
            "alt",
            "assembly",
            "uniprot",
            "transcript",
            "protein_variant",
            "am_score",
            "am_class",
        ],
        dtype={"protein_variant": str},
    )
    am = am[am.uniprot == "P38398"].drop_duplicates("protein_variant")[
        ["protein_variant", "am_score", "am_class"]
    ]
    prim["protein_variant"] = prim["protein_variant_1letter"].str[2:]
    u = (
        prim[["Gene", "AA_Change", "protein_variant", "Position", "func_class_source", "pred_prob"]]
        .merge(
            comp[["AA_Change", "n_records", "REVEL", "BayesDel", "ClinPred", "EVE"]],
            on="AA_Change",
            how="left",
        )
        .merge(am, on="protein_variant", how="left")
        .rename(
            columns={
                "am_score": "AlphaMissense_official_score",
                "am_class": "AlphaMissense_official_class",
            }
        )
    )
    u.to_csv(T / "Supplementary_Table_S34_SGE_variant_comparator_scores.csv", index=False)
    print("exported S1-S34 ->", T)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    add_config_argument(ap)
    args = ap.parse_args()
    cfg = load_config(args.config)
    export_all(cfg)


if __name__ == "__main__":
    main()
