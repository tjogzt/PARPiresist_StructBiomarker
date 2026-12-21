#!/usr/bin/env python3
"""Freeze unique protein variants and ClinVar ID maps (dedup_v1).

Author: Research Team (refactor)
Created: 2026-12-20
Inputs: results/intermediate/processed/features_scored.csv, features_pangene_v2.csv;
        inputs.clinvar_brca_highconf; results/intermediate/processed/clinvar_<GENE>_highconf.csv.
Outputs: results/intermediate/dedup_v1/features_brca_dedup_v1.csv, features_pangene_dedup_v1.csv,
         clinvar_id_map_brca_v1.csv, clinvar_id_map_pangene_v1.csv, frozen_manifest_v1.json.
Usage: python3 scripts/11_freeze_dedup_cohorts.py --config config/config.yaml
"""
import argparse, hashlib, json
from datetime import datetime, timezone
from pathlib import Path
import pandas as pd
import importlib

_common = importlib.import_module("01_common_utilities")
load_config = _common.load_config
add_config_argument = _common.add_config_argument
input_path = _common.input_path
output_path = _common.output_path


def sha(p: Path) -> str:
    h = hashlib.sha256()
    h.update(p.read_bytes())
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    add_config_argument(ap)
    args = ap.parse_args()
    cfg = load_config(args.config)
    feat = output_path(cfg, "processed/features_scored.csv")
    pg_path = output_path(cfg, "processed/features_pangene_v2.csv")
    brca_hc = input_path(cfg, "clinvar_brca_highconf")
    if not feat.is_file() or not pg_path.is_file():
        raise SystemExit("ERROR: missing features_scored or features_pangene_v2 (run 04/06)")
    out = output_path(cfg, "dedup_v1")
    out.mkdir(parents=True, exist_ok=True)
    sc = pd.read_csv(feat, dtype={"ClinVar_ID": str})
    pg = pd.read_csv(pg_path).reset_index(drop=True)
    # Attach ClinVar IDs to pan-gene rows by positional alignment with per-gene high-confidence files.
    pg_clin = [None] * len(pg)
    src_files = {}
    for gene in cfg["cohorts"]["brca_genes"]:
        src = pd.read_csv(brca_hc, dtype={"ClinVar_ID": str})
        src = src[src.Gene == gene].reset_index(drop=True)
        sub = pg[pg.Gene == gene].reset_index(drop=True)
        assert len(sub) == len(src), (gene, len(sub), len(src))
        assert (sub["AA_Change"].values == src["AA_Change"].values).all(), gene
        for i, idx in enumerate(pg[pg.Gene == gene].index):
            pg_clin[idx] = str(src.loc[i, "ClinVar_ID"])
        src_files[gene] = str(brca_hc)
    for gene in [g for g in cfg["cohorts"]["hrd_panel"] if g not in cfg["cohorts"]["brca_genes"]]:
        src = pd.read_csv(
            output_path(cfg, f"processed/clinvar_{gene}_highconf.csv"), dtype={"AlleleID": str}
        )
        src = src.reset_index(drop=True)
        sub = pg[pg.Gene == gene].reset_index(drop=True)
        assert len(sub) == len(src), (gene, len(sub), len(src))
        assert (sub["AA_Change"].values == src["AA_Change"].values).all(), gene
        for i, idx in enumerate(pg[pg.Gene == gene].index):
            pg_clin[idx] = str(src.loc[i, "AlleleID"])
        src_files[gene] = f"clinvar_{gene}_highconf.csv"
    pg["ClinVar_ID"] = pg_clin
    pg["AA_Change"] = pg["AA_Change"].astype(str).str.strip()
    sc["AA_Change"] = sc["AA_Change"].astype(str).str.strip()
    sc["ClinVar_ID"] = sc["ClinVar_ID"].astype(str)

    def cid_num(x):
        try:
            return int(x)
        except Exception:
            return 10**18

    def dedup(df, name):
        rows, maps = [], []
        for (gene, aa), sub in df.groupby(["Gene", "AA_Change"], sort=False):
            sub = sub.copy()
            sub["_cidnum"] = sub["ClinVar_ID"].map(cid_num)
            sub = sub.sort_values(
                ["Review_score", "_cidnum"], ascending=[False, True], kind="stable"
            )
            keep = sub.iloc[0]
            n = len(sub)
            ids_all = ";".join(sorted(set(sub["ClinVar_ID"].astype(str)), key=cid_num))
            rs_all = ";".join(str(int(v)) for v in sub["Review_score"])
            rows.append(keep.drop(labels=["_cidnum"]).to_dict())
            maps.append(
                {
                    "Gene": gene,
                    "AA_Change": aa,
                    "n_records": n,
                    "kept_ClinVar_ID": keep["ClinVar_ID"],
                    "merged_ClinVar_IDs": ids_all,
                    "all_Review_scores": rs_all,
                    "final_Review_score": int(keep["Review_score"]),
                    "Label": int(keep["Label"]),
                    "label_conflict": int(sub["Label"].nunique() > 1),
                    "review_conflict": int(sub["Review_score"].nunique() > 1),
                    "feature_conflict": ";".join(
                        [
                            c
                            for c in cfg["dedup"]["feature_conflict_check"]
                            if c in sub.columns and sub[c].nunique(dropna=False) > 1
                        ]
                    ),
                }
            )
        out_df, mp = pd.DataFrame(rows), pd.DataFrame(maps)
        if cfg["dedup"]["require_zero_label_conflicts"] and mp.label_conflict.sum() != 0:
            raise SystemExit(f"ERROR: {name} label conflicts found: {mp.label_conflict.sum()}")
        print(
            f"[{name}] {len(df)} -> {len(out_df)} unique | label conflicts {mp.label_conflict.sum()} | feature conflicts {(mp.feature_conflict != '').sum()}"
        )
        return out_df, mp

    brca, map_b = dedup(sc, "brca")
    pang, map_p = dedup(pg, "pangene")
    if len(brca) != int(cfg["cohorts"]["expected_brca_unique_n"]) or len(pang) != int(
        cfg["cohorts"]["expected_pangene_unique_n"]
    ):
        raise SystemExit(
            f"ERROR: unique counts {len(brca)}/{len(pang)} != expected {cfg['cohorts']['expected_brca_unique_n']}/{cfg['cohorts']['expected_pangene_unique_n']}"
        )
    if int(brca.Label.sum()) != int(cfg["cohorts"]["expected_brca_pathogenic_n"]):
        raise SystemExit("ERROR: BRCA pathogenic count mismatch")
    brca.to_csv(out / "features_brca_dedup_v1.csv", index=False)
    pang.to_csv(out / "features_pangene_dedup_v1.csv", index=False)
    map_b.to_csv(out / "clinvar_id_map_brca_v1.csv", index=False)
    map_p.to_csv(out / "clinvar_id_map_pangene_v1.csv", index=False)
    manifest = {
        "created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "rule": "unique protein variant = Gene + AA_Change; keep highest Review_score; tie-break smallest numeric ClinVar ID then original row index",
        "input_sha256": {"features_scored.csv": sha(feat), "features_pangene_v2.csv": sha(pg_path)},
        "output_sha256": {
            p.name: sha(p)
            for p in [
                out / "features_brca_dedup_v1.csv",
                out / "features_pangene_dedup_v1.csv",
                out / "clinvar_id_map_brca_v1.csv",
                out / "clinvar_id_map_pangene_v1.csv",
            ]
        },
        "counts": {
            "brca_input": len(sc),
            "brca_unique": len(brca),
            "pangene_input": len(pg),
            "pangene_unique": len(pang),
            "brca_pathogenic": int(brca.Label.sum()),
            "brca_benign": int((brca.Label == 0).sum()),
        },
    }
    (out / "frozen_manifest_v1.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(
        f"wrote dedup outputs: BRCA {len(brca)} (pathogenic {int(brca.Label.sum())}, benign {int((brca.Label == 0).sum())}), pan-gene {len(pang)}"
    )


if __name__ == "__main__":
    main()
