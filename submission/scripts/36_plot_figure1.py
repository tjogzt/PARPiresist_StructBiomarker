#!/usr/bin/env python3
"""Plot Figure 1 overview: pathogenicity classes, genes and protein domains of the 172-variant cohort.

Author: Research Team (refactor)
Created: 2026-12-20
Inputs: results/intermediate/processed/features_172_variants.csv.
Outputs: results/figures/Figure1_overview.pdf; results/intermediate/figure_annotations/Figure1_overview.json.
Usage: python3 scripts/36_plot_figure1.py --config config/config.yaml
"""
import argparse, json
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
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
    d = pd.read_csv(output_path(cfg, "processed/features_172_variants.csv"))
    classes = ["Pathogenic", "Likely Pathogenic", "Benign"]
    ccounts = [int((d.Original_Class == c).sum()) for c in classes]
    genes = ["BRCA1", "BRCA2"]
    gcounts = [int((d.Gene == g).sum()) for g in genes]
    doms = ["BRCT", "RING", "BRC", "DBD", "Other"]
    dcounts = [int((d.Domain == x).sum()) for x in doms]
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.2))
    cols = ["#4C72B0", "#DD8452", "#55A868"]
    for ax, vals, labels, title, color in zip(
        axes,
        [ccounts, gcounts, dcounts],
        [classes, genes, doms],
        ["A  Pathogenicity class", "B  Gene", "C  Protein domain"],
        cols,
    ):
        bars = ax.bar(labels, vals, color=color)
        ax.set_title(title, fontsize=10, loc="left")
        ax.set_ylabel("Variants" if ax is axes[0] else "")
        ax.spines[["top", "right"]].set_visible(False)
        for b, v in zip(bars, vals):
            ax.text(b.get_x() + b.get_width() / 2, v + 1, str(v), ha="center", fontsize=8)
    fig.tight_layout()
    fig_path = Path(cfg["paths"]["figures_dir"]) / "Figure1_overview.pdf"
    fig_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(fig_path)
    plt.close(fig)
    ann = {
        "figure": "Figure1_overview",
        "class_counts": dict(zip(classes, ccounts)),
        "gene_counts": dict(zip(genes, gcounts)),
        "domain_counts": dict(zip(doms, dcounts)),
        "n": len(d),
    }
    ann_path = output_path(cfg, "figure_annotations/Figure1_overview.json")
    ann_path.write_text(json.dumps(ann, indent=2) + "\n")
    print("wrote Figure1", ann)


if __name__ == "__main__":
    main()
