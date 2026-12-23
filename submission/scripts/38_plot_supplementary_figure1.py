#!/usr/bin/env python3
"""Plot Supplementary Figure S1: variant curation QC flow for the initial 172-variant cohort.

Author: Research Team (refactor)
Created: 2026-12-20
Inputs: config figures.qc_flow; results/intermediate/processed/features_172_variants.csv.
Outputs: results/figures/Supplementary_Fig1.pdf; results/intermediate/figure_annotations/Supplementary_Fig1.json.
Usage: python3 scripts/38_plot_supplementary_figure1.py --config config/config.yaml
"""
import argparse, json
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import importlib

_common = importlib.import_module("01_common_utilities")
load_config = _common.load_config
add_config_argument = _common.add_config_argument
output_path = _common.output_path
from pathlib import Path


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    add_config_argument(ap)
    args = ap.parse_args()
    cfg = load_config(args.config)
    q = cfg["figures"]["qc_flow"]
    d = pd.read_csv(output_path(cfg, "processed/features_172_variants.csv"))
    assert len(d) == int(q["final_cohort"]) == 172
    nplp = int(d.Original_Class.isin(["Pathogenic", "Likely Pathogenic"]).sum())
    nblb = int(len(d) - nplp)
    fig, ax = plt.subplots(figsize=(8.2, 3.0))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 4)
    ax.axis("off")
    boxes = [
        (0.4, "Initial compilation", q["initial_compiled"], "#4C72B0"),
        (3.0, "After synonymous removal", q["after_synonymous"], "#55A868"),
        (5.6, "Final analytical cohort", q["final_cohort"], "#C44E52"),
    ]
    for x, title, n, col in boxes:
        ax.add_patch(
            FancyBboxPatch(
                (x, 1.4), 2.0, 1.3, boxstyle="round,pad=0.04", fc=col, ec="none", alpha=0.9
            )
        )
        ax.text(x + 1.0, 2.35, title, ha="center", fontsize=9, color="white")
        ax.text(
            x + 1.0,
            1.82,
            f"{n} variants",
            ha="center",
            fontsize=11,
            color="white",
            fontweight="bold",
        )
    for x0, lab in [
        (2.48, f"−{q['synonymous_excluded']} synonymous"),
        (5.08, f"−{q['duplicates_excluded']} duplicates / non-unique"),
    ]:
        ax.add_patch(
            FancyArrowPatch(
                (x0, 2.05), (x0 + 0.46, 2.05), arrowstyle="-|>", mutation_scale=12, color="#555555"
            )
        )
        ax.text(x0 + 0.23, 2.28, lab, ha="center", fontsize=7.2)
    ax.text(
        6.6,
        0.95,
        f"{nplp} pathogenic / likely pathogenic  ·  {nblb} benign / likely benign",
        ha="center",
        fontsize=8.5,
    )
    fig.tight_layout()
    fig_path = Path(cfg["paths"]["figures_dir"]) / "Supplementary_Fig1.pdf"
    fig_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(fig_path)
    plt.close(fig)
    ann = {
        "figure": "Supplementary_Fig1",
        "qc_flow": q,
        "n_pathogenic_likely_pathogenic": nplp,
        "n_benign_likely_benign": nblb,
    }
    output_path(cfg, "figure_annotations/Supplementary_Fig1.json").write_text(
        json.dumps(ann, indent=2) + "\n"
    )
    print("wrote Supplementary_Fig1", ann)


if __name__ == "__main__":
    main()
