#!/usr/bin/env python3
"""Quantify FoldX computability by label/domain/region proxy and review-score distribution training vs VUS.

Author: Research Team (refactor)
Created: 2026-12-20
Inputs: results/intermediate/dedup_v1/features_brca_dedup_v1.csv; foldx_fair_merged.csv; dedup_v1_rerun/vus_predictions_4models_v1_clean.csv.
Outputs: results/intermediate/enhance_004/{foldx_missingness_label,foldx_missingness_domain,foldx_missingness_disorder_proxy,review_score_training_vs_vus}.csv.
Usage: python3 scripts/26_foldx_missingness.py --config config/config.yaml
"""
import argparse, re
import numpy as np, pandas as pd
from scipy.stats import fisher_exact, chi2_contingency
import importlib

_common = importlib.import_module("01_common_utilities")
load_config = _common.load_config
add_config_argument = _common.add_config_argument
output_path = _common.output_path
AA3TO1 = _common.AA_3TO1


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    add_config_argument(ap)
    args = ap.parse_args()
    cfg = load_config(args.config)
    out = output_path(cfg, "enhance_004/foldx_missingness_label.csv").parent
    d = pd.read_csv(output_path(cfg, "dedup_v1/features_brca_dedup_v1.csv"))
    fx = pd.read_csv(output_path(cfg, "foldx_fair_merged.csv"))

    def split(aa):
        mm = re.match(r"^p\.([A-Za-z]{3})(\d+)([A-Za-z]{3})$", str(aa))
        return mm.groups() if mm else (None, None, None)

    d["fx_key"] = [
        f"{r.Gene}|{r.Position}|{AA3TO1.get(split(r.AA_Change)[0], '?')}|{AA3TO1.get(split(r.AA_Change)[2], '?')}"
        for r in d.itertuples()
    ]
    fx["fx_key"] = (
        fx["Gene"]
        + "|"
        + fx["Position"].astype(str)
        + "|"
        + fx["ref1"].astype(str)
        + "|"
        + fx["alt1"].astype(str)
    )
    d["foldx_computable"] = d.fx_key.isin(set(fx.fx_key)).astype(int)
    assert d.foldx_computable.sum() == 167
    tab = pd.crosstab(d.Label, d.foldx_computable)
    a = int(tab.loc[1, 1])
    b = int(tab.loc[1, 0])
    c = int(tab.loc[0, 1])
    e = int(tab.loc[0, 0])
    OR, p = fisher_exact([[a, b], [c, e]])
    pd.DataFrame(
        [
            dict(group="pathogenic", n=a + b, foldx_computable=a, prop_computable=a / (a + b)),
            dict(group="benign", n=c + e, foldx_computable=c, prop_computable=c / (c + e)),
            dict(fisher_or=OR, fisher_p=p),
        ]
    ).to_csv(out / "foldx_missingness_label.csv", index=False)
    dom = (
        d.groupby("Domain")
        .agg(
            n=("foldx_computable", "size"),
            foldx_computable=("foldx_computable", "sum"),
            n_pathogenic=("Label", "sum"),
        )
        .reset_index()
    )
    dom["prop_computable"] = dom.foldx_computable / dom.n
    dom["n_benign"] = dom.n - dom.n_pathogenic
    dom.sort_values("n", ascending=False).to_csv(out / "foldx_missingness_domain.csv", index=False)
    d["region"] = np.where(
        d.Domain == "Other", "Other (unannotated proxy)", "Annotated functional domain"
    )
    reg = (
        d.groupby("region")
        .agg(n=("foldx_computable", "size"), foldx_computable=("foldx_computable", "sum"))
        .reset_index()
    )
    reg["prop_computable"] = reg.foldx_computable / reg.n
    reg.to_csv(out / "foldx_missingness_disorder_proxy.csv", index=False)
    v = pd.read_csv(output_path(cfg, "dedup_v1_rerun/vus_predictions_4models_v1_clean.csv"))
    tr = d.Review_score.value_counts(normalize=True).sort_index()
    vu = v.Review_score.value_counts(normalize=True).sort_index()
    rs = pd.DataFrame({"score": sorted(set(tr.index) | set(vu.index))})
    rs["training_n"] = [int((d.Review_score == s).sum()) for s in rs.score]
    rs["training_pct"] = 100 * rs.training_n / len(d)
    rs["vus_n"] = [int((v.Review_score == s).sum()) for s in rs.score]
    rs["vus_pct"] = 100 * rs.vus_n / len(v)
    rs.to_csv(out / "review_score_training_vs_vus.csv", index=False)
    tab2 = np.array([[rs.training_n.iloc[i], rs.vus_n.iloc[i]] for i in range(len(rs))])
    print("chi2", chi2_contingency(tab2)[:2])
    print("missingness outputs complete")


if __name__ == "__main__":
    main()
