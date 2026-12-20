#!/usr/bin/env python3
"""Build the 167-variant FoldX subset table from the dedup feature table and BuildModel results."""
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
b = pd.read_csv(ROOT / "data/processed/dedup_v1/features_brca_dedup_v1.csv")
f = pd.read_csv(ROOT / "results/foldx_buildmodel_ordered_results.csv")
ok = f[f.status == "ok"].copy()

map3 = {"A":"Ala","R":"Arg","N":"Asn","D":"Asp","C":"Cys","Q":"Gln","E":"Glu","G":"Gly","H":"His",
        "I":"Ile","L":"Leu","K":"Lys","M":"Met","F":"Phe","P":"Pro","S":"Ser","T":"Thr","W":"Trp","Y":"Tyr","V":"Val"}
b["ref1"] = b.Ref_AA.map({v:k for k,v in map3.items()})
b["alt1"] = b.Alt_AA.map({v:k for k,v in map3.items()})
mg = ok.merge(b, on=["Gene","Position","ref1","alt1"], how="left", validate="one_to_one")
assert len(mg) == 167 and mg.AA_Change.notna().all() and mg.Label.isin([0,1]).all()
cols = ["Gene","Position","ref1","alt1","foldx_ddg","foldx_sd","status","AA_Change","ClinVar_ID","Domain",
        "Domain_importance","In_functional_domain","Is_PPI_interface","Review_score","Label","BLOSUM62",
        "Grantham","Combined_score"]
mg[cols].to_csv(ROOT / "data/processed/dedup_v1/foldx_subset_167_v1.csv", index=False)
print("wrote", len(mg), "variants; pathogenic", int(mg.Label.sum()), "benign", int((mg.Label==0).sum()))
