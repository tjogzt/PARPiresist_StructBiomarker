#!/usr/bin/env python3
"""Build the final 8-row Table 2 (dedup_v1) from the frozen repeated-CV summary and pan-gene breakdown."""
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
pb = pd.read_csv(ROOT / "results/dedup_v1_rerun/pangene_breakdown_summary.csv")
gmap = {"brca630_six":("BRCA1/2 six-feature (primary)",630), "brca630_seven":("BRCA1/2 seven-feature (sensitivity)",630),
        "atm99_six":("ATM only six-feature",99), "atm99_seven":("ATM only seven-feature",99),
        "nonbrca167_six":("Pooled non-BRCA (8 genes) six-feature",167), "nonbrca167_seven":("Pooled non-BRCA (8 genes) seven-feature",167),
        "pangene797_six":("All 10 genes six-feature",797), "pangene797_seven":("All 10 genes seven-feature",797)}
rows = []
for k,(name,n) in gmap.items():
    z=pb.loc[pb.model==k].iloc[0]
    rows.append({"Model":name,"N":n,"AUC":f"{z.auc_mean:.3f}","AUC SD":f"{z.auc_sd:.3f}",
                 "PR-AUC":f"{z.pr_auc_mean:.3f}","Sensitivity":f"{z.sensitivity_mean:.3f}",
                 "Specificity":f"{z.specificity_mean:.3f}","Brier":f"{z.brier_mean:.3f}"})
out=ROOT/"submission_preparation/my_manuscript/tables_final/Table2_ML_performance.csv"
pd.DataFrame(rows).to_csv(out,index=False)
print("wrote",out)
