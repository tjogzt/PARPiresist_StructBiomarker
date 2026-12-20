#!/usr/bin/env python3
"""Rebuild all submission exports from the single canonical manuscript source and canonical CSVs.

Canonical manuscript: submission_preparation/my_manuscript/MANUSCRIPT_FULL_LENGTH.md
Canonical main tables: tables_final/Table1_stability_combined.csv, Table2_ML_performance.csv
Canonical supplementary tables: tables_final/Supplementary_Table_S1..S19.csv (S12 supplied as CSV separately)
"""
from pathlib import Path
import hashlib
import subprocess

import pandas as pd
from docx import Document
from docx.enum.section import WD_ORIENT
from docx.enum.text import WD_BREAK
from docx.shared import Inches, Pt

ROOT = Path(__file__).resolve().parents[1]
MM = ROOT / "submission_preparation" / "my_manuscript"
TF = MM / "tables_final"
MAIN = MM / "MANUSCRIPT_FULL_LENGTH.md"
PDF_FONT_ARGS = ["-V", "mainfont=Times New Roman", "-V", "monofont=Menlo"]


def run(cmd, cwd=None):
    print("RUN", " ".join(str(c) for c in cmd))
    cp = subprocess.run([str(c) for c in cmd], cwd=cwd or ROOT,
                        text=True, capture_output=True)
    if cp.returncode != 0:
        print(cp.stdout[-2000:])
        print(cp.stderr[-2000:])
        raise SystemExit(cp.returncode)
    return cp


def export_manuscript():
    run(["pandoc", str(MAIN), "--standalone", "--from=markdown", "--to=latex",
         "--pdf-engine=xelatex", *PDF_FONT_ARGS, "-o", str(MM / "manuscript.tex")])
    run(["pandoc", str(MAIN), "--from=markdown", "-o", str(MM / "manuscript.docx")])
    run(["pandoc", str(MAIN), "--from=markdown", "-o", str(MM / "manuscript.pdf"),
         "--pdf-engine=xelatex", "-V", "geometry:margin=1in", "-V", "fontsize=11pt",
         "-V", "linestretch=1.2", *PDF_FONT_ARGS])


def export_supplementary_notes():
    src = MM / "SUPPLEMENTARY_NOTES_v01.md"
    assert src.is_file()
    run(["pandoc", str(src), "-o", str(MM / "SUPPLEMENTARY_NOTES_v01.pdf"),
         "--pdf-engine=xelatex", "-V", "geometry:margin=1in", "-V", "fontsize=11pt",
         "-V", "linestretch=1.2", *PDF_FONT_ARGS])
    run(["pandoc", str(src), "-o", str(MM / "SUPPLEMENTARY_NOTES_v01.docx")])

def export_main_tables():
    t1 = pd.read_csv(TF / "Table1_stability_combined.csv")
    t2 = pd.read_csv(TF / "Table2_ML_performance.csv", dtype=str)
    md = [
        "# Main Tables",
        "",
        "**Table 1. FoldX 5.1 BuildModel ΔΔG for the 11 structurally mappable variants in the 172-variant cohort.**",
        "",
        t1.to_markdown(index=False),
        "",
        "**Table 2. Repeated position-grouped 5-fold cross-validation (30 seeds) of the primary six-feature XGBoost model and sensitivity models.** AUC is the mean and AUC SD the standard deviation across 30 seed-level means (pathogenic positive); PR-AUC, sensitivity, specificity and Brier are means across seeds. Balanced accuracy and AUC 2.5th–97.5th percentiles are in Supplementary Table S6.",
        "",
        t2.to_markdown(index=False),
        "",
    ]
    src = TF / "Tables_Main_source_v01.md"
    src.write_text("\n".join(md) + "\n", encoding="utf-8")
    run(["pandoc", str(src), "-o", str(TF / "Tables_Main_PDF.pdf"),
         "--pdf-engine=xelatex", "-V", "geometry:margin=0.8in", *PDF_FONT_ARGS])
    run(["pandoc", str(src), "-o", str(TF / "Tables_Main_Word.docx")])


SUPP_CAPTIONS = {
    "S1": "Analytical cohort of 172 BRCA missense variants (initial cohort).",
    "S2": "Feature matrix for the 630 unique high-confidence BRCA1/2 missense variants.",
    "S3": "AlphaMissense benchmark on the 621 matched variants and matched XGBoost results.",
    "S4": "Unique BRCA1/2 VUS prediction summary (n=5,238; primary BRCA-only six-feature model and three sensitivity models).",
    "S5": "GDSC2 olaparib cohort composition and the unified <=100 μM usable-IC50 definition.",
    "S6": "Repeated position-grouped 5-fold CV performance (30 seeds) for BRCA-only, ATM-only, pooled non-BRCA and all-10-gene models (six/seven features).",
    "S7": "Gene panel used for the homologous-recombination-deficiency analyses (10 genes).",
    "S8": "Domain boundary, function and mutation-count details in the 630 unique variants.",
    "S9": "ClinVar ID mapping and deduplication audit for BRCA630 and PanGene797.",
    "S10": "Unified VUS 2 x 2 sensitivity counts and agreement against the primary BRCA-only six-feature model.",
    "S11": "Per-variant FoldX 5.1 BuildModel results for the ordered-region candidates (167 ok, 2 failed), with annotations.",
    "S12": "Per-variant VUS predictions for all 5,238 unique BRCA1/2 VUS: primary BRCA-only six-feature probabilities/classes plus three sensitivity-model probabilities/classes and annotation fields (CSV-only).",
    "S13": "Feature-group ablation on BRCA630 (30 seeds).",
    "S14": "Per-fold metrics for 30 seeds x 6 models (BRCA630, pan-gene797, AlphaMissense-matched621; six/seven features).",
    "S15": "Seed-level summary (mean, SD, 2.5-97.5th percentiles) for the same 6 models and 8 metrics.",
    "S16": "FoldX 167-subset AUC: bootstrap and DeLong 95% CIs, and paired-bootstrap AUC differences vs BLOSUM62 and Grantham.",
    "S17": "FoldX incremental model: per-seed mean AUC/sensitivity/specificity for six features vs six+FoldX on the 167 subset (30 seeds).",
    "S18": "FoldX incremental model summary: mean paired AUC difference, SD, range and positive seeds.",
    "S19": "Per-variant AlphaMissense scores/classes for the 621 unique matched variants.",
    "S20": "External validation in BRCA1 saturation genome editing (Findlay 2018): primary non-overlap and sensitivity analyses.",
    "S21": "Per-variant BRCA1 SGE features, functional classes and six-feature model predictions (n=1,837) - supplied as CSV.",
    "S22": "Time-independent ClinVar validation: newly classified BRCA1/2 missense variants after 2026-05-15 (n=69), not in the 630 training set.",
    "S23": "Calibration of the six-feature model: 10 equal-frequency bins from seed-mean OOF probabilities (n=630).",
    "S24": "Threshold utility at fixed cut-offs 0.50, 0.80 (pathogenic) and 0.20 (benign).",
    "S25": "Subgroup performance: BRCA1 vs BRCA2, per-domain, and FoldX-computable vs not-computable subsets.",
    "S26": "Comparator panel (REVEL, BayesDel, ClinPred; EVE unavailable): coverage, matched-subset AUC and paired AUC differences vs the six-feature model.",
    "S27": "FoldX computability (missingness) by label, domain and annotated-region proxy.",
    "S28": "VUS orthogonal check: overlap of primary predicted classes with BRCA1 SGE functional classes.",
    "S29": "VUS orthogonal check: overlap of primary predicted classes with post-snapshot ClinVar reclassifications.",
    "S30": "SGE primary-set comparator context: AlphaMissense, REVEL, BayesDel and ClinPred coverage/AUC with 95% CI and paired AUC differences vs the six-feature model (EVE unavailable).",
    "S31": "FoldX DeltaDeltaG discrimination of SGE functional classes (FUNC vs LOF) in SGE variants with available FoldX results (n=154; training-overlap noted).",
    "S32": "Per-variant FoldX SGE analysis set (n=154) with SGE classes, FoldX ddG/SD and six-feature prediction (CSV-only).",
    "S33": "SGE primary-set domain-stratified six-feature model performance (RING/BRCT/Other): n, AUC, false-positive rate and specificity.",
    "S34": "Per-variant primary SGE comparator scores (AlphaMissense official, REVEL, BayesDel, ClinPred; n=1,508; CSV-only).",
}


def add_docx_table(doc, df):
    # keep widths inside a landscape letter page with narrow margins
    page_width = doc.sections[0].page_width - doc.sections[0].left_margin - doc.sections[0].right_margin
    ncol = max(len(df.columns), 1)
    table = doc.add_table(rows=1, cols=ncol)
    table.style = "Table Grid"
    table.autofit = True
    hdr = table.rows[0].cells
    for i, c in enumerate(df.columns):
        hdr[i].text = str(c)
    for row in df.itertuples(index=False, name=None):
        cells = table.add_row().cells
        for i, v in enumerate(row):
            cells[i].text = "" if pd.isna(v) else str(v)
    # set font size for table text
    for row in table.rows:
        for cell in row.cells:
            for p in cell.paragraphs:
                for r in p.runs:
                    r.font.size = Pt(5.5)
    return table


def export_supplementary_tables():
    doc = Document()
    sec = doc.sections[0]
    sec.orientation = WD_ORIENT.LANDSCAPE
    sec.page_width, sec.page_height = sec.page_height, sec.page_width
    sec.left_margin = sec.right_margin = Inches(0.28)
    sec.top_margin = sec.bottom_margin = Inches(0.35)
    doc.styles["Normal"].font.size = Pt(7)

    doc.add_heading("Supplementary Tables", level=0)
    doc.add_paragraph("Generated from the canonical tables_final/*.csv files after the dedup_v1 freeze, 2026-12-20. "
                      "Supplementary Tables S1-S34 are continuous (no gap). "
                      "Supplementary Tables S12 (5,238 per-variant VUS predictions), S21 (1,837 SGE per-variant predictions), S32 (154 FoldX-SGE variant rows) and S34 (1,508 SGE comparator rows) are supplied as separate CSV files. "
                      "GDSC2 is reported as Supplementary Figure S2 and Supplementary Note 1 (SUPPLEMENTARY_NOTES_v01.md).")
    supp_order = [f"S{i}" for i in range(1, 35) if i not in (12, 21, 32, 34)]
    for j, k in enumerate(supp_order):
        f = next(TF.glob(f"Supplementary_Table_{k}_*.csv"))
        df = pd.read_csv(f, low_memory=False)
        p = doc.add_paragraph()
        r = p.add_run(f"Supplementary Table {k}. {SUPP_CAPTIONS[k]}")
        r.bold = True
        r.font.size = Pt(8)
        add_docx_table(doc, df)
        if j < len(supp_order) - 1:
            doc.add_page_break()
    out = TF / "Tables_Supplementary_Word.docx"
    doc.save(out)
    print("wrote", out)


def main():
    assert MAIN.is_file()
    export_manuscript()
    export_supplementary_notes()
    export_main_tables()
    export_supplementary_tables()
    print("done: canonical manuscript + main tables + supplementary Word export")


if __name__ == "__main__":
    main()
