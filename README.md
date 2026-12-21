# PARPiresist_StructBiomarker — v1.2.0 (standardized reconstruction)

> **New organized submission package (branch `submission/organized-20261222`, 2026-12-22):** see [`submission/README.md`](submission/README.md) for the refactored, English-commented code package with centralized configuration, generated figures/tables and validation logs. It is derived from the published v1.2.0 snapshot; the `v1.2.0` tag, GitHub release and Zenodo record remain unchanged. The v1.2.0 documentation below still describes that published snapshot. The two previously pending optional steps have since been executed locally with verified real resources: FoldX 5.1 BuildModel (script `09`) and complete ORCESTRA GDSC2 RDS preparation (script `10`); see [`submission/docs/OPTIONAL_STEPS_EXECUTION.md`](submission/docs/OPTIONAL_STEPS_EXECUTION.md). Large third-party/licensed resources are not committed.

Released v1.2.0 of the standardized analysis pipeline (2026-12-21). This release supersedes the v1.1.0 analysis layout while preserving the published v1.1.0 tree and tag unchanged. **Zenodo version DOI: 10.5281/zenodo.25479134; concept DOI: 10.5281/zenodo.25445493; GitHub tag: v1.2.0.** Original project code, `submission_preparation/` and `_bridge/` are not part of this release repository and were not modified by the release commit.

- Previous v1.1.0 (unchanged): GitHub commit `04ecdc283cea949a5f7e25175589db212a5fb3d0`; Zenodo version DOI `10.5281/zenodo.25451728`, concept DOI `10.5281/zenodo.25445493`.
- Current v1.2.0: GitHub tag `v1.2.0`; Zenodo version DOI `10.5281/zenodo.25479134` (concept DOI `10.5281/zenodo.25445493`).
- Training definitions, seeds, thresholds and core model numbers are unchanged. Under approved PARP-VUS-002, VUS interface boundaries are unified to the training definition (primary VUS counts: 795 likely pathogenic, 4,443 likely benign, 3,176 high-confidence); Figure 2 is domain-only panels A/B. Provenance and sensitivity audit history are in [`docs/provenance.md`](docs/provenance.md) and [`RELEASE_NOTES_v1.2.0.md`](RELEASE_NOTES_v1.2.0.md).
- Full input packaging/disposition: [`docs/input_manifest.md`](docs/input_manifest.md) and `data/frozen/MANIFEST.tsv`.

## Clone-and-run data setup

Large or license-restricted inputs are **not** committed; small/medium frozen curated inputs required for deterministic reproduction are bundled under `data/frozen/` (~6.1 MB). After cloning, only the raw ClinVar snapshot (`data/external/clinvar.tsv.gz`, 439 MB, SHA-256 `2f591d4e…`) must be supplied; comparator scores are fetched live from MyVariant.info (network required). FoldX binary/resources and a complete GDSC2 RDS are optional/user-supplied for engine regeneration.

- **Frozen inputs included:** `data/frozen/` — curated BRCA 644 high-confidence table, initial 172 structural tables, AlphaMissense BRCA1/2 TSV subset (CC BY-NC-SA 4.0), FoldX BuildModel result tables, curated GDSC2 truth table, Findlay 2018 SGE xlsx, and compressed temporal ClinVar BRCA rows slice. SHA-256/size/source/license/disposition are in `data/frozen/MANIFEST.tsv` and `docs/input_manifest.md`.
- **Not bundled:** raw ClinVar TSV (download/verify via `01_download_clinvar.py`; pinned official NCBI archive URL and snapshot SHA-256; version drift explicitly warns and exits non-zero); comparator caches (dbNSFP/MyVariant CC BY-NC-ND 4.0 — live fetch via `26_fetch_comparators.py`, failures exit non-zero, never cache-as-fetch); FoldX 5.1 binary/rotabase/PDB (license; user-supplied); GDSC2 raw RDS (official GDSC site returned 404/410; bundled curated truth table used for S2; `09_prepare_gdsc2.R` retained for a complete RDS).

**Licences:** code MIT (`LICENSE`, copied verbatim from v1.1.0). AlphaMissense data CC BY-NC-SA 4.0; Findlay/ClinVar/GDSC/MyVariant-dbNSFP remain under their source terms; FoldX is third-party and not redistributed.

## Repository layout

```
config/config.yaml                 centralized paths/scientific parameters + frozen input paths
scripts/common.py                  shared config/path/domain/PPI/sequence-score helpers (only non-numbered script)
scripts/01_download_clinvar.py     verify/download pinned inputs; --download-raw-to test mode
scripts/02_build_cohorts.py ... scripts/17_predict_vus.R    B1 core
scripts/18_build_sge_features.py ... scripts/39_export_result_tables.py  B2 external validation/comparators/figures/tables
scripts/40_validate_canonical_numbers.py                      B1+B2 canonical + external + figure annotation ledger (34 checks)
data/frozen/                       bundled small/medium frozen inputs + MANIFEST.tsv
results/figures/                   generated standard-name figures (Figure1-4, Supplementary_Fig1-4)
results/tables/                    generated Table2 + Supplementary Tables S1-S34 + B1 table_s12
docs/provenance.md                 source gaps, frozen-input rules, sensitivity checks, GDSC/FoldX/download notes
docs/workflow.md                   topological complete workflow B1+B2
docs/input_manifest.md             full B1+B2 input packaging/disposition
requirements.txt, requirements_R.txt  pinned environments
```

## Complete run order (B1 + B2)

From repository root, after providing raw ClinVar at `data/external/clinvar.tsv.gz` (SHA-256 `2f591d4ea919e81f0094c32f5901dbb3afad39a8d8de5c59ea9029d2d3a49ccc`):

```bash
# B1 core
python3 scripts/01_download_clinvar.py --config config/config.yaml
python3 scripts/02_build_cohorts.py --config config/config.yaml
python3 scripts/03_build_brca_features.py --config config/config.yaml
python3 scripts/04_score_sequence_features.py --config config/config.yaml
python3 scripts/05_build_vus_features.py --config config/config.yaml
python3 scripts/06_build_pangene_features.py --config config/config.yaml
python3 scripts/07_match_alphamissense.py --config config/config.yaml
python3 scripts/08_run_foldx_buildmodel.py --config config/config.yaml --dry-run   # omit --dry-run only with licensed FoldX files
# 09 optional: needs complete GDSC2 RDS (local copy truncated; S2 uses frozen truth table)
Rscript scripts/09_prepare_gdsc2.R --config config/config.yaml
python3 scripts/10_freeze_dedup_cohorts.py --config config/config.yaml
python3 scripts/11_build_foldx_subset.py --config config/config.yaml
Rscript scripts/12_analyze_foldx_subset.R --config config/config.yaml
Rscript scripts/13_run_primary_cv.R --config config/config.yaml
Rscript scripts/14_run_pangene_subgroups.R --config config/config.yaml
Rscript scripts/15_run_feature_ablation.R --config config/config.yaml
python3 scripts/16_prepare_vus_table.py --config config/config.yaml
Rscript scripts/17_predict_vus.R --config config/config.yaml
# B2 external validation / comparators / figures / tables
python3 scripts/18_build_sge_features.py --config config/config.yaml
python3 scripts/19_build_new_clinvar_features.py --config config/config.yaml
Rscript scripts/20_predict_external.R --config config/config.yaml
python3 scripts/21_validate_external.py --config config/config.yaml
Rscript scripts/22_generate_oof_predictions.R --config config/config.yaml
python3 scripts/23_calibrate_thresholds.py --config config/config.yaml
python3 scripts/24_subgroup_analysis.py --config config/config.yaml
python3 scripts/25_foldx_missingness.py --config config/config.yaml
python3 scripts/26_fetch_comparators.py --config config/config.yaml --dataset all   # live MyVariant; failures non-zero
python3 scripts/27_comparator_metrics.py --config config/config.yaml
python3 scripts/28_vus_orthogonal_checks.py --config config/config.yaml
python3 scripts/29_sge_foldx_domain_analysis.py --config config/config.yaml
Rscript scripts/30_make_figure4_sources.R --config config/config.yaml
Rscript scripts/31_plot_figure4.R --config config/config.yaml
python3 scripts/32_make_table2.py --config config/config.yaml
Rscript scripts/33_plot_figure3.R --config config/config.yaml
Rscript scripts/34_plot_supplementary_figure2.R --config config/config.yaml
python3 scripts/35_plot_figure1.py --config config/config.yaml
Rscript scripts/36_plot_figure2.R --config config/config.yaml
python3 scripts/37_plot_supplementary_figure1.py --config config/config.yaml
python3 scripts/38_plot_supplementary_figures_s3_s4.py --config config/config.yaml
python3 scripts/39_export_result_tables.py --config config/config.yaml
python3 scripts/40_validate_canonical_numbers.py --config config/config.yaml
```

If a required input is missing/invalid, scripts raise/exit non-zero; no literature/dummy/mock fallback exists. All scripts accept `--config`, use repo-relative config paths and English logs only.

## Validation summary (clean outside-project run)

B1: 14/14 canonical checks; 40/40 frozen target files equal. B2: external validation/table outputs other than the five VUS-dependent tables (S4/S10/S12/S28/S29) equal frozen values; the five VUS tables reflect the approved unified counts; B1+B2 extended validator 39/39 PASS; external validation reproduced: SGE primary n=1,508 AUC 0.626, comparator AUCs AlphaMissense 0.892 / REVEL 0.847 / BayesDel 0.866 / ClinPred 0.833, temporal ClinVar n=69 AUC 0.829; FoldX SGE n=154 AUC 0.851. Figure 1/3/4/S1/S2/S3/S4 annotations match frozen values. Under PARP-VUS-002, VUS PPI boundaries were unified to training boundaries (primary likely pathogenic 795, likely benign 4,443, high-confidence 3,176) and Figure 2 was replaced by a two-panel domain-architecture figure (top-20 panel A removed). Live MyVariant fetch in the clean run matched frozen comparator score tables exactly. See parent-project `reports/_audit/PARP_CODE_001_B2_REPRO_REPORT.md`.

## Citation and versioning

`CITATION.cff` is the v1.2.0 release citation: version `v1.2.0`, date `2026-12-21`, Zenodo version DOI `10.5281/zenodo.25479134`; the concept DOI `10.5281/zenodo.25445493` is retained for all versions. Release change notes are in `RELEASE_NOTES_v1.2.0.md`.
