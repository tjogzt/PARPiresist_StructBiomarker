# Release notes — PARPiresist_StructBiomarker v1.2.0 (2026-12-21)

**Zenodo version DOI:** 10.5281/zenodo.25479134  
**Concept DOI (all versions, unchanged):** 10.5281/zenodo.25445493  
**GitHub:** https://github.com/tjogzt/PARPiresist_StructBiomarker — tag `v1.2.0`  
**License:** MIT for code/documentation; bundled third-party data retain their source terms (AlphaMissense CC BY-NC-SA 4.0; see `data/frozen/LICENSE_AlphaMissense.md`).

This release succeeds v1.1.0 (version DOI 10.5281/zenodo.25451728; unchanged). It contains the standardized reproducible analysis pipeline (scripts 01–40), centralized configuration, bundled small frozen inputs, provenance/input manifests, and validation utilities. Generated outputs are reproducible from the documented commands and are not committed to the repository.

## Three changes in v1.2.0

1. **Code standardization and reconstruction.** The analysis was reorganized into topologically numbered scripts 01–40 plus `scripts/common.py` and a single `config/config.yaml`, replacing the historical scattered scripts. B1 (core through VUS prediction) and B2 (external validation, comparators, figures/tables) were reconstructed and validated in a clean outside-project copy. Frozen v1.1.0 outputs were reproduced exactly for unaffected analyses; all provenance gaps are recorded in `docs/provenance.md`, and clone-and-run input packaging is in `docs/input_manifest.md` and `data/frozen/MANIFEST.tsv`. Code and documentation are MIT-licensed; AlphaMissense data remain CC BY-NC-SA 4.0.
2. **VUS protein–protein interface boundaries unified to the manuscript/training definition.** BRCA1–BARD1 boundaries are 24–65 and BRCA2–DSS1 boundaries are 2481–2832, matching the manuscript Methods and the training feature table. The legacy VUS feature table used different boundaries (24–64; 2670–2799); under the approved unification, 306 unique VUS variants (180 positions; 624 raw VUS records) change interface status 0→1, and the primary six-feature model's VUS counts change from **607 → 795 likely pathogenic**, **4,631 → 4,443 likely benign**, and **3,259 → 3,176 high-confidence**. Four-model counts (LP/HC) become 795/3,176 (BRCA-only six), 1,319/2,178 (BRCA-only seven), 1,073/1,992 (pan-gene six), and 1,446/1,471 (pan-gene seven). Training model performance, FoldX, external validation, Table 1/Table 2 and Figure 4 are unchanged. Full audit: `reports/_audit/PARP_VUS_001_AUDIT.md` and `PARP_VUS_002_EXECUTION_REPORT.md` in the parent project.
3. **Figure 2 panel A (top-20 recurrent-variant chart) removed.** Audit found the old top-20 labels/frequencies were not traceable to the stated TCGA pan-cancer cohort or to available TCGA/cBioPortal public data (20/20 absent from TCGA PanCancer Atlas and local TCGA-OV data; only 2/20 occurred in non-PanCancer cBioPortal studies with mismatched frequency/cohort, 18/20 lacked an exact source). Per author decision, the unsourced panel and its TCGA mutation-table dependency were removed; Figure 2 now contains only the BRCA1 and BRCA2 domain-architecture panels, relabelled **A (BRCA1 domain structure)** and **B (BRCA2 domain structure)**. The related caption text and TCGA source description used only for that panel were deleted; `Figure2_domain_architecture.pdf` is the release figure filename (renamed from `Figure2_oncoprint.pdf`), and the submission upload file remains `Figure_2.pdf`. Core findings are unchanged.

## Validation summary

- Clean-clone full pipeline (01–40; script 09 optional GDSC RDS unavailable/truncated, S2 uses the curated frozen truth table): **39/39** validator checks pass.
- Unaffected outputs exact vs frozen v1.1.0 comparisons: training core AUC 0.869831 (reported 0.870), sensitivity 0.677549, specificity 0.899866; FoldX 167/630 AUC 0.829710; external SGE n=1,508 AUC 0.626296; temporal ClinVar n=69 AUC 0.828869; SGE comparators AlphaMissense 0.892048 / REVEL 0.847007 / BayesDel 0.865880 / ClinPred 0.833294; SGE FoldX n=154 AUC 0.850996. Table 2/Table 1 and Figure 4/Figure 1/3/S1–S4 unchanged; only the five VUS-dependent supplementary tables (S4/S10/S12/S28/S29) intentionally change.
- Known provenance limitations are retained in `docs/provenance.md`: curated BRCA 644 input, legacy DDG annotation positions (not used by B2 analyses), GDSC2 official source unavailable/local RDS truncated (curated truth table used for Figure S2), FoldX engine not redistributed, ClinVar raw live-download test returned an incomplete transfer and was rejected (curated snapshot verified by SHA-256).

## Reproducibility notes

- Small frozen inputs are bundled under `data/frozen/` with SHA-256 in `data/frozen/MANIFEST.tsv`. Raw ClinVar (439 MB) is not bundled; `scripts/01_download_clinvar.py` pins the official archive URL and validates completeness/gzip/SHA-256, explicitly rejecting version drift/incomplete downloads.
- Comparator scores are fetched live from MyVariant.info via `scripts/26_fetch_comparators.py`; network/HTTP failures exit non-zero (HTTP 404 per-variant no-record recorded separately). No cache-as-fetch substitution.
- FoldX 5.1 binary/rotabase/PDB resources and a complete GDSC2 RDS are user-supplied; frozen FoldX BuildModel results and curated GDSC truth table are included.
- Generated outputs were validated in `/tmp/parp_vus_002_clean` and are regenerated by the documented pipeline; they are not part of this source/Zenodo repository snapshot.

## Files and citation

See `CITATION.cff` for the v1.2.0 citation (version `v1.2.0`, date `2026-12-21`, DOI `10.5281/zenodo.25479134`; concept DOI `10.5281/zenodo.25445493`). `README.md` documents the complete run order, input packaging and validation summary. `release_checksums_sha256.txt` lists SHA-256 checksums of the release files (generated after this file; excludes itself).
