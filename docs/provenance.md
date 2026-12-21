# Provenance and reconstruction notes (v1.2.0, B1+B2)

This document records exactly how frozen v1.1.0 inputs were re-used and where provenance gaps remain. No missing value was filled from memory; when an input is absent or invalid, scripts fail rather than substitute literature/approximate values.

## 1. Frozen input checksums (B1 clean-copy snapshot)

| Input | Bytes | SHA-256 |
|---|---:|---|
| `external/clinvar.tsv.gz` | 439,137,019 | `2f591d4ea919e81f0094c32f5901dbb3afad39a8d8de5c59ea9029d2d3a49ccc` |
| `processed/clinvar_missense_highconf.csv` | 87,032 | `c2a5b38c4dd75937002c0c9fa9bf6523494881bbbe99de572c550dce011bb01a` |
| `external/initial_cohort/cleaned_missense_variants.csv` | 14,352 | `278f153af34e853c15bb230af4326906a7b82a6c51fbda8bb28bc5847746ab61` |
| `external/initial_cohort/mutations_input.csv` | — | `c65b2da0840d7e4233af9a3d620f5e1184b3b0632d9b0afced00e0139c20b375` |
| `processed/AlphaMissense_BRCA1_BRCA2.tsv.gz` | 321,606 | `23f006b6aaa5e49869cdaf25e3ccf6f73e2ccd114bda1b21d90df69d08995344` |
| `processed/foldx_buildmodel_ordered_results.csv` | 5,946 | `111b463f2d46435fbe449ecc0694834d7c223caa3c0183235050bba0d1e94e68` |
| `processed/foldx_buildmodel_172_results.csv` | 439 | `7111e28da169831bc4b1648eafc6abf735356d7e9337ac575de50b96857c5804` |
| `raw/drug_response/GDSC2_updated.rds` | 85,868,544 | `ca2d279a9137cd215ac6b874cea288e1baf9f8068c803da2cc14a5871544c8f0` (truncated; see §4) |

## 2. Reconstruction of previously missing generators (B1)

Each replacement script was run in a project-outside clean copy and compared row-by-row against the frozen v1.1.0 output (shape, column order, keys and values).

| Frozen target | Deterministic reconstruction rule | Result |
|---|---|---|
| `features_172_variants.csv` (172×10) | Read `structural_biomarker/foldx/mutations_input.csv` (222 rows). Keep non-synonymous rows (`Ref_AA != Mut_AA`), drop duplicate `(Gene, Mutation, Position)` → 172 rows in corrected canonical order. Take DDG/Original_Class/Domain from the 172-row `cleaned_missense_variants.csv` by identical row order (152→172 values verified equal). Derive `DDG_category` (>2 High, >0.5 Moderate, >−0.5 Neutral, else Stable), `Domain_importance`/`In_functional_domain` from configured initial-cohort domain map, `outcome`=1 for Pathogenic/Likely Pathogenic. | 172×10; all values identical to frozen table |
| `features_pangene_v2.csv` (986×12) | First 644 rows = exact 12-column subset of canonical `features_scored.csv` (BRCA1/2). Append 342 non-BRCA rows rebuilt from the 8 `clinvar_<GENE>_highconf.csv` tables with shared domain/PPI/scoring config; non-BRCA PPI is zero-coded. | 986×12; all values identical |
| `features_with_am.csv` (633×19) | Read `features_scored.csv` and AlphaMissense BRCA1/2 TSV; map UniProt P38398→BRCA1, P51587→BRCA2; convert one-letter protein_variant to three-letter `AA_Change`; group by (Gene, AA_Change) taking max score (4 decimals) and modal class; inner-join preserving `features_scored` order; drop sequence-score columns to retain frozen schema. | 633 rows / 621 unique keys; all values identical |
| `foldx_fair_merged.csv` (167×14) | Keep `status=="ok"` rows from frozen BuildModel results (167/169), merge one-to-one with dedup BRCA features on (Gene, Position, ref1, alt1), rename `Combined_score→Combined`, `Domain_importance→DomainImp`, `In_functional_domain→InDom`, `Is_PPI_interface→PPI`; cast six feature columns to float. | 167×14; all values identical |
| VUS clean table (5,238×26) | 05 rebuilds 10,708 VUS feature records from raw ClinVar using unified training PPI boundaries (PARP-VUS-002); 16 deduplicates by (Gene, AA_Change), keeping first record and replacing only for strictly higher Review_score → 5,238; 17 trains four dedup models and writes probabilities/classes for BRCA-only/pan-gene × six/seven; drops legacy pre-dedup prediction columns. | 5,238×26; primary likely pathogenic 795 / likely benign 4,443 / high-confidence 3,176 (see PARP-VUS-002 note) |

Additional exact matches verified in B1: 8 non-BRCA high-confidence cohorts (ATM 202, CHEK2 16, PALB2 38, BRIP1 24, RAD51C 20, RAD51D 8, BARD1 26, RAD51 8); `features_scored.csv` (644×20); dedup BRCA630/pan-gene797 and four ClinVar-ID maps; `foldx_subset_167_v1.csv`; `cv_per_fold_all.csv`, `cv_summary_all.csv`, `alphamissense_matched621.csv`, `paired_diff_*.csv`; `pangene_breakdown_*`, `ablation_630.csv`; FoldX subset CI/incremental files; `vus_unique_input.csv` base columns.

## 3. Input provenance gaps and decisions

1. **BRCA 644 high-confidence cohort (`clinvar_missense_highconf.csv`) — frozen curated upstream input.** The local raw ClinVar TSV (8,980,556 records; 439 MB; access date 2026-05-24) parses to far more expert-panel/multiple-submitter records when filtered by the current generic rule; the 644-row v1.1.0 table cannot be deterministically regenerated from the present raw snapshot. It is treated as a frozen curated upstream input and passed through unmodified; no rows or values were invented or approximated. This is the main remaining provenance gap for full raw-to-model regeneration.
2. **Stale `features_integrated.csv` artifact.** The old frozen `features_integrated.csv` uses an earlier PPI definition (BRCA1–BARD1 24–65; BRCA2–DSS1 2670–2800), whereas the canonical frozen `features_scored.csv` (and the v1.1.0 manuscript Methods) uses BRCA1–BARD1 24–65 and BRCA2–DSS1 2481–2832. The canonical downstream pipeline depends on `features_scored.csv`; current v1.2.0 config therefore uses 2481–2832 and reproduces canonical `features_scored.csv` exactly. The historical `features_integrated.csv` is not used as a correctness reference for PPI count; its 40 differing PPI assignments are documented stale-intermediate evidence, not a changed scientific definition.
3. **VUS feature PPI boundaries — historical legacy and unification (PARP-VUS-002).** The frozen v1.1.0 `brca_vus_with_features.csv` was generated with older PPI boundaries (BRCA1–BARD1 24–64; BRCA2–DSS1 2670–2799), which contradicted the manuscript Methods/training definition (24–65; 2481–2832). B1 initially kept a `vus_legacy` profile to reproduce frozen v1.1.0 VUS counts exactly (607/3,259) and documented the discrepancy. Under PARP-VUS-001 audit, the authors verified the manuscript declares the training boundaries and approved unification; PARP-VUS-002 removes `vus_legacy`, makes script 05 use the training `domains.interfaces`, and rebaselines VUS predictions to 795 likely pathogenic / 4,443 likely benign / 3,176 high-confidence. The legacy 607/3,259 values are historical only; sensitivity showed 624/10,708 raw records or 306/5,238 unique VUS changed PPI (all 0→1).
4. **Legacy DDG annotation positions.** `features_172_variants.csv` uses 10 corrected mutation positions relative to `cleaned_missense_variants.csv` (e.g., p.V1688L at 1688 vs cleaned p.V1686L at 1686). The canonical frozen `features_scored.csv` DDG/DDG_source columns were populated from the older cleaned positions (10 rows differ in which gene+position carries DDG); DDG is **not** one of the six/seven model features and no reported AUC/count depends on this column. To match frozen feature tables exactly, `03_build_brca_features.py` uses the frozen cleaned positions for DDG lookup while `features_172_variants.csv` uses the corrected mutation list. Any future scientific correction of this annotation must be explicit and is out of B1 scope.
5. **AlphaMissense download fallback removed.** `07_match_alphamissense.py` requires the real local TSV and raises if absent. The legacy `d1_alphamissense.py` literature fallback is not present.

## 4. External-tool/data limitations observed in B1

- **GDSC2 RDS is truncated locally.** The original and staged `GDSC2_updated.rds` have size 85,868,544 bytes and SHA-256 `ca2d279a…`; `gzip -t` fails with “unexpected end of file”, and R `readRDS` fails identically on the original. Script 09 is implemented and preserved, but it could not be executed in B1. The frozen `gdsc2_brca_ic50.csv` (542 lines; 8 truncating / 534 WT) exists from v1.1.0; B1 canonical metrics do not depend on GDSC. A complete RDS must be supplied before B2 reruns script 09. This is an external input integrity failure, not a code fallback.
- **FoldX engine not executed.** FoldX 5.1 binary/PDB resources are not redistributed and the full BuildModel run is expensive; B1 verification uses the frozen FoldX BuildModel result tables as external engine outputs. `08_run_foldx_buildmodel.py --dry-run` validates input parsing and structure mapping: 169 ordered-region tasks and 11 initial-cohort tasks. Running without `--dry-run` requires user-supplied licensed FoldX files under `foldx.engine.dir`; missing files exit non-zero. README states license/self-provision requirement.
- **ClinVar network download not exercised.** `01_download_clinvar.py` verifies cached raw snapshot SHA-256 and exits non-zero on missing/failed download. In B1 clean copy, the cached snapshot was verified (`2f591d4e…`); the exact archive URL in config is a template for the environment's future-dated snapshot. No approximate download or literature fallback exists.
- **Frozen inputs are not redistributed.** They are read from a user-populated `data/` directory per `data/README.md`; `data/` in git contains only README and `.gitkeep`.

## 5. B1 acceptance summary

B1 canonical checks in the original B1 clean-copy run were 14/14: 630 unique BRCA (241/389), 797 pan-gene, primary AUC 0.869831→0.870, sensitivity 0.677549→0.678, specificity 0.899866→0.900, AlphaMissense 621 AUC 0.955927→0.956, FoldX 167/630. After PARP-VUS-002 unification, VUS 5,238 has 795 likely pathogenic and 3,176 high-confidence; the original 607/3,259 values are superseded historical reproducibility values. Exact per-file values and hashes are in the parent-project report `reports/_audit/PARP_CODE_001_B1_REPRO_REPORT.md`.

---

# B2 provenance addendum (2026-12-20)

## A. GDSC2 official re-download attempt and resolution

Per B2 instruction, official GDSC2 sources were attempted: `https://www.cancerrxgene.org/` and `/downloads` returned **HTTP 410**; `https://cog.sanger.ac.uk/cancerrxgene/GDSC_release/public/GDSC2_updated.rds` and `GDSC_fitted_dose_response.xlsx` (plus 25Feb20/27Jul22 alternatives) returned **HTTP 404**; legacy `ftp.sanger.ac.uk/.../current_release/` paths returned **404**. The local `GDSC2_updated.rds` remains truncated (gzip fails; 85,868,544 bytes; SHA-256 `ca2d279a…`). Therefore, as permitted by the user instruction, `data/frozen/gdsc2_brca_ic50.csv` (542 lines; 8 truncating / 534 WT; 4 truncating / 143 WT usable ≤100 µM) is used as the **curated frozen truth table** for Supplementary Fig. S2. `09_prepare_gdsc2.R` remains available and requires a complete user-supplied RDS; this provenance limitation is **not解除** and remains open pending a valid RDS or author confirmation of the curated truth table.

## B. Frozen input packaging

Small/medium frozen inputs are bundled under `data/frozen/` with SHA-256 in `data/frozen/MANIFEST.tsv`: curated BRCA 644 high-confidence cohort, initial 172 structural tables, AlphaMissense BRCA1/2 TSV subset (CC BY-NC-SA 4.0; see `data/frozen/LICENSE_AlphaMissense.md`), frozen FoldX BuildModel result tables, curated GDSC2 truth table, Findlay SGE xlsx, compressed temporal ClinVar BRCA slice. The TCGA mutation RDS was removed in PARP-VUS-002 when Figure 2 panel A was deleted. Non-bundled inputs (raw ClinVar 439 MB, dbNSFP/MyVariant comparator caches under CC BY-NC-ND 4.0, FoldX binary, GDSC RDS, raw temporal ClinVar archive) have explicit download/fetch script or user-supply disposition in `docs/input_manifest.md`. A clone therefore needs only the raw ClinVar snapshot plus network for comparator fetch to run the full B1+B2 pipeline; FoldX engine/GDSC RDS are not needed for the validated result path.

## C. Sensitivity check 1 — VUS PPI boundary (historical B2 audit; subsequently unified in PARP-VUS-002)

Before PARP-VUS-002, canonical v1.1.0-reproduction VUS features used legacy boundaries (BRCA1–BARD1 24–64; BRCA2–DSS1 2670–2799), while training features/manuscript declared BRCA1–BARD1 24–65 and BRCA2–DSS1 2481–2832. This section records the historical sensitivity check that led to the approved unification; current outputs now use the unified training boundaries (see §H). Recomputing VUS features under the **training boundaries** (same models, seeds, thresholds) in an isolated directory changed 624/10,708 raw VUS feature records' PPI code (all from 0→1; 622 BRCA2, 2 BRCA1); at the deduplicated 5,238-variant prediction unit this is **306 unique variants / 180 positions** (305 BRCA2, 1 BRCA1). DSS1-marked records increased 376→998, BARD1 100→102, RAD51 unchanged 322. Counts changed as follows:

| Model | Canonical LP | Training-boundary LP | ΔLP | Canonical HC | Training-boundary HC | ΔHC | Class discordant | HC status changed | Mean |Δprob| | Max |Δprob| |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| BRCA-only six (primary) | 607 | 795 | +188 | 3,259 | 3,176 | −83 | 188 | 221 | 0.0243 | 0.749 |
| BRCA-only seven | 1,067 | 1,319 | +252 | 2,175 | 2,178 | +3 | 252 | 215 | 0.0270 | 0.760 |
| Pan-gene six | 874 | 1,073 | +199 | 2,011 | 1,992 | −19 | 199 | 201 | 0.0218 | 0.672 |
| Pan-gene seven | 1,217 | 1,446 | +229 | 1,427 | 1,471 | +44 | 229 | 168 | 0.0225 | 0.705 |

Under the approved unification the primary becomes **795/3,176** (from historical 607/3,259); this was a substantive boundary sensitivity, not a rounding effect. Current outputs are unified; the historical 607/3,259 values are retained only in v1.1.0-reproduction reports. Audit ledger: parent-project `reports/_audit/PARP_CODE_001_B2_SENSITIVITY_VUS_PPI.csv` and `..._CHANGED_ROWS.csv`.

## D. Sensitivity check 2 — legacy DDG column usage (report only; canonical unchanged)

The six-feature primary and seven-feature sensitivity feature sets are `BLOSUM62, Grantham, Combined_score, Domain_importance, In_functional_domain, Is_PPI_interface` (+ `Review_score`); **DDG is not a model feature**. Static audit of B2 scripts 18–39 found no use of the legacy `DDG`/`DDG_source` columns for any model, metric, calibration, subgroup, missingness, comparator, orthogonal, figure or effect calculation. B2 FoldX analyses use only `foldx_ddg` (FoldX 5.1 BuildModel continuous ΔΔG) from `foldx_fair_merged.csv` / frozen FoldX result tables (scripts 24, 29, 33, 39 Table S1/S11/S16–S18/S31–S32). The only B2 occurrence of the legacy DDG columns is as carried annotation when exporting `Supplementary_Table_S2_features_630.csv` (full dedup feature matrix). Therefore there is no estimate to quantify for B2 analyses; the earlier B1 canonical tables retain the legacy annotation columns for byte/value parity, and DDG-based conclusions should use BuildModel `foldx_ddg`, not the legacy column.

## E. External validation and comparator live verification

Clean-copy B2 run reproduced frozen external predictions/metrics exactly: SGE unique 1,837 (in-630 163; primary non-overlap FUNC/LOF n=1,508, AUC 0.626296), temporal ClinVar n=69 (48 pathogenic / 21 benign; AUC 0.828869). SGE comparator AUCs: AlphaMissense 0.892048, REVEL 0.847007, BayesDel 0.865880, ClinPred 0.833294; SGE FoldX n=154 AUC 0.850996. `26_fetch_comparators.py` performed real MyVariant.info requests in the clean run (no cache substitution): BRCA630 coverage REVEL 621/BayesDel 624/ClinPred 624/EVE 0; SGE primary protein coverage REVEL 1,507/BayesDel 1,508/ClinPred 1,508/EVE 0. Three BRCA HTTP 404 records (rs=-1/non-SNV) are recorded as per-variant no-record, not accepted scores; transient timeouts were retried; other HTTP/network failures exit non-zero. Freshly fetched comparator tables matched frozen comparator score/coverage/paired-difference tables exactly.

## F. Figure/table verification notes

Before PARP-VUS-002, all 34 Supplementary Tables S1–S34 and Table 2 exported by scripts 32/39 matched frozen v1.1.0 submission CSVs; after approved VUS unification only the VUS-dependent tables S4/S10/S12/S28/S29 intentionally differ (new unified values), while the other 30 tables remain exact. Figure 1/3/4 and Supplementary S1/S2/S3/S4 annotations matched frozen values; Figure 4 OOF AUC 0.864, six-feature 30-seed mean 0.870±0.006, seven 0.879±0.007; Fig 3 n=11 (10 P/LP, 1 benign), FoldX subset 167/630 AUC 0.830 (95% CI 0.761–0.890); S2 4 truncating / 143 WT usable; S3 slope 1.040, intercept 0.025, ECE 0.057, Brier 0.133; S4 SGE n=1,508 AUC 0.626 and new ClinVar n=69 AUC 0.829. **Figure 2 data-source resolution (PARP-VUS-002):** audit found old top-20 labels had no verifiable TCGA pan-cancer/local source; the authors approved deletion of panel A. `36_plot_figure2.R` now draws only the BRCA1/BRCA2 domain-architecture panels (relabelled A/B) from config domains; the top-20 recurrence panel, TCGA mutation RDS input and related caption text were removed. Under PARP-RELEASE-001 the internal figure filename is `Figure2_domain_architecture.pdf` (renamed from `Figure2_oncoprint.pdf`); the submission upload name remains `Figure_2.pdf`.

## G. ClinVar download script live test

`01_download_clinvar.py --download-raw-to` was tested to a temporary validation directory against the pinned official NCBI URL `https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/archive/variant_summary_2026-05.txt.gz`. The server declared 438,947,296 bytes but the connection returned only 9,039,580 bytes (truncated gzip); the script detected the Content-Length/gzip incompleteness and exited non-zero **without accepting or staging** the partial download. (An earlier iteration before adding completeness checks returned 10,343,580 bytes and triggered the explicit SHA-256 VERSION DRIFT warning, exit code 2.) The curated cached raw snapshot (439,137,019 bytes; SHA-256 `2f591d4e…`) was used for clean validation. No new/drifted snapshot was silently adopted.


## H. PARP-VUS-002 execution addendum (2026-12-20)

Per author decision, the candidate and submission materials were updated to unify VUS PPI boundaries to the manuscript/training definition (BRCA1 24–65; BRCA2 2481–2832; RAD51 BRC intervals unchanged) and to delete Figure 2 panel A. Candidate `config.yaml` no longer has `vus_legacy`; `05_build_vus_features.py` calls the unified `is_ppi_interface` default; `36_plot_figure2.R` is domain-only (panels A/B). New unified VUS counts: primary likely pathogenic 795, likely benign 4,443, high-confidence 3,176; four models LP/HC 795/3,176, 1,319/2,178, 1,073/1,992, 1,446/1,471. The old 607/3,259 values are historical (v1.1.0 reproduction) and are superseded. Training AUC/calibration, FoldX, external validation, Table 1/2 and Figure 4 are unchanged; S4/S10/S12/S28/S29 and related submission exports were updated. The AlphaMissense data licence is separately documented in `data/frozen/LICENSE_AlphaMissense.md` (CC BY-NC-SA 4.0; code MIT does not apply to that data). Detailed execution validation is in parent-project `reports/_audit/PARP_VUS_002_EXECUTION_REPORT.md`.
