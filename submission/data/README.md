# Data directory

Small/medium frozen curated inputs required for deterministic B1+B2 reproduction are bundled under `data/frozen/` (~6.1 MB) with SHA-256 in `data/frozen/MANIFEST.tsv`; see `../docs/input_manifest.md` for sources, licenses and non-bundled inputs.

Bundled frozen inputs:
- `frozen/clinvar_missense_highconf.csv` — curated 644 BRCA high-confidence cohort
- `frozen/cleaned_missense_variants.csv`, `frozen/mutations_input.csv` — initial 172 structural cohort and corrected mutation list
- `frozen/AlphaMissense_BRCA1_BRCA2.tsv.gz` — AlphaMissense BRCA1/2 subset (**CC BY-NC-SA 4.0**, separate from code MIT; see `frozen/LICENSE_AlphaMissense.md`; attribution/noncommercial share-alike)
- `frozen/foldx_buildmodel_ordered_results.csv`, `frozen/foldx_buildmodel_172_results.csv` — frozen FoldX 5.1 BuildModel results (binary not bundled; user supplies licensed FoldX for new runs)
- `frozen/gdsc2_brca_ic50.csv` — curated GDSC2 olaparib truth table; verified bit-identical to rerun from complete ORCESTRA RDS on 2026-12-22
- `frozen/findlay_2018/41586_2018_461_MOESM3_ESM.xlsx` — Findlay SGE supplementary data (source terms)
- `frozen/clinvar_20261215_brca_rows.tsv.gz` — compressed temporal ClinVar BRCA rows slice

Not bundled (large or license-restricted):
- `external/clinvar.tsv.gz` — raw ClinVar snapshot (439 MB; SHA-256 `2f591d4e…`). `scripts/02_download_clinvar.py` pins the official NCBI archive URL and verifies download completeness/gzip/SHA; test in this session returned an incomplete server transfer and was explicitly rejected (not accepted as new data). Place the curated snapshot here or re-download with `--download-raw-to`.
- Comparator caches are fetched live via `scripts/27_fetch_comparators.py` (MyVariant.info/dbNSFP; CC BY-NC-ND 4.0); failures exit non-zero, no cache-as-fetch substitution.
- FoldX binary/resources are third-party/user-supplied and not redistributed; locally the verified binary, molecules and repaired PDBs are under ignored `../tools/foldx/`.
- Complete GDSC2 RDS is locally under ignored `raw/drug_response/GDSC2_orcestra_zenodo5787145.rds` (1,560,079,648 bytes; MD5 matches ORCESTRA Zenodo record 5787145; CC BY 4.0). See `../docs/OPTIONAL_STEPS_EXECUTION.md`.

Public Git tracking includes `data/frozen/` and formal outputs under `results/figures`, `results/tables`, `results/optional_regenerated`; large runtime-only `data/raw/`, intermediate results and FoldX engine files are ignored locally.
