# Optional steps 09 and 10 — execution report (2026-12-22)

Both items previously marked `pending_confirmation` were completed locally with verified real resources. Neither external resource is redistributed in the public commit; only small regenerated tabular outputs and this provenance record are included.

## 09 — FoldX 5.1 BuildModel

### Engine and resources

- Binary: FoldX 5.1 (c), Mach-O 64-bit x86_64, 10,680,704 bytes, SHA-256 `3d2a9e588dd138f7a45978d5e52bc24f468aa4a76b9a77732fdd18f8ccd0b479`. It is the user's archived copy at `archive/legacy_project/tools/foldx/foldx_20261231`; run on macOS arm64 through Rosetta. It was copied to ignored local runtime path `submission/tools/foldx/` for the default config and is **not** tracked by Git or redistributed.
- `molecules/`: 15 resource files from the user's archived FoldX distribution (bundle SHA-256 `a18316a75bc4893e2dc4d5ab456f1bbcd32c8a4d49ad7de72e944a3ea1be971c`), also ignored/not redistributed.
- `rotabase.txt`: no external file was supplied or fabricated. Official FoldX v5 documentation states the rotamer library is managed automatically for version 5. A direct probe deleted/omitted rotabase.txt: FoldX still ran and reproduced the archived BuildModel result for p.Val1688Leu exactly (mean ΔΔG 0.00315871 kcal/mol, SD 0.502479). Script 09 was updated to link `rotabase.txt` only if present and otherwise rely on the verified v5 built-in handling; it now requires the executable and optionally links `molecules/`.
- Input structures were repaired with the same FoldX binary (`RepairPDB`) from real PDB files:
  - `1JNX_Repair.pdb` (from archived 1JNX.pdb; SHA-256 `5ee2b866…`) — repair completed exit 0.
  - `1JM7_Repair.pdb` (from archived NMR PDB 1JM7.pdb; SHA-256 `a8768533…`) — repair completed exit 0.
  - `1N0W_Repair.pdb` (from project raw PDB `data/foldx_structures/1N0W.pdb`; SHA-256 `0271f807…`) — repair completed exit 0.
- These repaired PDBs and binary/resources live under ignored `submission/tools/foldx/`; original archived/raw inputs were not modified.

### Execution

- Command actually executed: `python3 scripts/09_run_foldx_buildmodel.py --config ../backup/test_run/config_test.yaml` from `submission/`, with isolated engine copy, work directory and results under `backup/test_run/`.
- Exit 0; wall time 907.93 s (user 6,362.75 s); 10 workers; 5 independent BuildModel runs per task.
- 644-cohort ordered-region mapping: **169 unique tasks → 167 ok, 2 `no_average_rc255`** (BRCA1 p.D1818G and p.N1819S), exactly the status pattern of the frozen result table.
- Initial 172-cohort mapping: **11 tasks → 11 ok**.

### Validation against frozen outputs

- Ordered table: 169/169 variant keys matched frozen; status identical; 167 ok rows compared. Mean absolute ΔΔG difference 3.70×10⁻⁵ kcal/mol, maximum absolute difference **0.00618 kcal/mol**, maximum SD difference 0.01201 — consistent stochastic FoldX runs, not bit-identical for every variant.
- Initial table: 11/11 keys matched; status identical; ΔΔG and SD differences **0.0**.
- Regenerated outputs: `results/optional_regenerated/foldx_buildmodel_ordered_results_rerun.csv`, `foldx_buildmodel_172_results_rerun.csv`; machine-readable comparison `foldx_rerun_summary.json`.
- Detailed run log is preserved in the project audit area (`reports/_audit/organization_20261222/optional_steps/`).

## 10 — GDSC2 olaparib truth table

### Source and integrity

- Official current Sanger Cell Model Passports downloads page was consulted; it now exposes GDSC2 raw dose-response CSV/ZIP and fitted XLSX, while the legacy GDSC `.rds` endpoint is retired (HTTP 410/404).
- The complete RDS was obtained from the public ORCESTRA GDSC2 Zenodo record: DOI `10.5281/zenodo.5787145`, record `https://zenodo.org/records/5787145`, title “GDSC2”, publication date 2021-12-16, license CC BY 4.0. Direct file: `https://zenodo.org/records/5787145/files/GDSC2.rds?download=1`.
- Downloaded bytes: **1,560,079,648**. Zenodo MD5 `e6fc02954e3ad117829b0e96ef7564f1` → local MD5 **matches**. Local SHA-256 `f9d7a7aec8e59e0e7343658ba16a2b7e3d49788b014af74734ab03a0941ecef4`; `gzip -t` exit 0; R `readRDS` succeeds. The earlier 85,868,544-byte copy remains identified as truncated and is not used.
- Local path: `data/raw/drug_response/GDSC2_orcestra_zenodo5787145.rds` (hard-linked under ignored `submission/data/raw/drug_response/` for the default config). Size 1.56 GB exceeds normal GitHub limits and is intentionally ignored, not committed.

### Compatibility fix and execution

- The published ORCESTRA object is a legacy `PharmacoSet`; `readRDS` succeeds but direct slot access fails under installed PharmacoGx 3.12.2 until upgraded in memory. Script 10 now calls `updateObject(gdsc)` after reading; this changes only the in-memory S4 class representation, not source data.
- Script 10 now also verifies configured expected file size and MD5 before reading and fails non-zero on mismatch/truncation.
- Command: `Rscript scripts/10_prepare_gdsc2.R --config config/config.yaml` from `submission/` using the locally supplied verified RDS. Exit 0, wall 16.15 s.
- Output: **542 cell lines; BRCA-truncating 8; BRCA-missense 0; wild-type 534; usable IC50 ≤100 µM 147**.
- Output file SHA-256 `dd07638267ee245a4d7177722dc205765c4d32dd09567ae0603709e958b09131` is **bit-identical to the previously frozen curated truth table**. The regenerated copy is `results/optional_regenerated/gdsc2_brca_ic50_rerun.csv`; metadata/checks in `gdsc2_rerun_summary.json`.

## Resulting status

- `inputs.gdsc2_rds` and its checksum/source fields: **confirmed and executed**.
- `foldx.engine.*` and repaired structure inputs: **confirmed locally and executed**; binary/resources remain user-supplied and are not published due third-party license/size.
- The earlier raw-to-curated-644 provenance gap for `clinvar_missense_highconf.csv` is a separate frozen-input limitation and remains documented in `docs/provenance.md`; it is not affected by these two optional runs.
