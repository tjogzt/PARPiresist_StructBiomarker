# Refactor changelog — submission package (2026-12-22)

Baseline: `github_release_v1.2.0/` (published v1.2.0; immutable, untouched). All modifications below apply only to the separate `submission/` copy.

## 1. File naming and ordering

- Renamed shared helper `common.py` to `01_common_utilities.py`.
- Shifted every topologically numbered script by +1: original `01`–`40` became `02`–`41`. All scripts now follow `NN_<english_function>.<ext>` with two-digit numbers starting at `01`.
- Rewrote Python imports from `from common import ...` to `importlib.import_module("01_common_utilities")` so a numbered module filename is importable without a non-numbered compatibility shim.
- Updated script-name references in README and docs; removed the obsolete release checksum list copied from the published release.

## 2. Formatting and comment system

- Python: formatted all scripts with Black (line length 100), preserved existing English docstrings with purpose/author/created/inputs/outputs/usage, removed unused imports/constants reported by pyflakes, and added comments at configuration resolution, validation thresholds and core branches.
- R: reflowed dense one-line statements using base R `parse` + `deparse` (no semantic edits), added English header metadata/comments and inline comments around library loading, root/config resolution, stochastic seeding, grouped-fold creation, model fitting, predictions and output writing.
- No Chinese comments/docstrings/program output were present in the release scripts; all newly added comments are English. Business data and manuscript text were not translated.

## 3. Configuration centralization

- Threshold literals `0.5`, `0.8`, `0.2` in Python validation/calibration/subgroup/export scripts now come from `cfg["thresholds"]`.
- Bootstrap/CI quantiles (`2.5/97.5` or `0.025/0.975`) now derive from `cfg["bootstrap"]["ci"]`; calibration bin count from `cfg["calibration"]["n_bins"]`; subgroup eligibility from `cfg["subgroups"]["min_n"]`/`min_class_n`; z quantile from `scipy.stats.norm.ppf` at configured confidence.
- R scripts 13–16/21/23/31 now read expected cohort sizes and confidence bounds from the centralized config; added explicit expected-count keys under `cohorts` for FoldX subset, non-BRCA/ATM, SGE unique/primary, temporal ClinVar and FoldX SGE.
- Added `docs/configuration_register.csv` with one row per config leaf (276 rows): config item, real data source type/location, read method, default, missing handling, reusable variable name, confirmation status and notes.
- Deliberately retained literals: algorithmic zero/one/index/size constants; test-oracle expectations inside `41_validate_canonical_numbers.py` (golden regression checks, not operating controls); presentation geometry/font values in plotting scripts. These are recorded in `docs/CODE_AUDIT.md`.

## 4. Generated outputs and validation

- Ran scripts `02`–`41` (except optional `09` licensed FoldX engine and `10` incomplete GDSC2 raw RDS) against the real verified raw ClinVar snapshot using an isolated test config/results directory under `backup/test_run/`.
- Step `01_common_utilities.py` resolved data/results paths inside `submission/`; `27_fetch_comparators.py` completed a live MyVariant fetch with exit 0.
- All executed scripts exited 0; `41_validate_canonical_numbers.py` reported **39/39 checks passed**.
- Copied generated `results/figures/*.pdf` (8) and `results/tables/` (Table2 + S1–S34) into the submission package; added frozen final Table1 from the manuscript tables. Six regenerated tables differ from prior frozen CSVs only in floating-point last-digit serialization or row-order-insensitive values; canonical validation passes. Original final tables remain untouched in `submission_preparation/`.
- Excluded raw/intermediate outputs, logs, caches, `.DS_Store`, pyc and backup/test directories from submission.

## 5. Pending items (not guessed)

- `inputs.gdsc2_rds` and all `foldx.engine.*` settings are marked `pending_confirmation` in the configuration register: raw GDSC2 RDS is truncated/missing and FoldX binary/resources are third-party user-supplied.
- `clinvar_brca_highconf` is confirmed as a frozen curated input with the raw-to-644 provenance gap documented in `docs/provenance.md`; no synthetic data were introduced.
