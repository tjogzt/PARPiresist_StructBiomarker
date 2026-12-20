# Data provenance — dedup_v1 frozen release

## ClinVar snapshot

- Source: NCBI ClinVar tab-delimited variant summary, https://www.ncbi.nlm.nih.gov/clinvar/ (bulk download).
- Local raw file: data/external/clinvar.tsv.gz (not redistributed; 439,137,019 bytes; file modification date 2026-05-24 03:01:31 local).
- Snapshot date used in the manuscript: **downloaded 24 May 2026; latest record LastEvaluated 15 May 2026** (a streaming scan of the raw TSV found LastEvaluated dates through 15 May 2026; the VUS subset has LastEvaluated dates through 29 April 2026).
- Raw-file SHA-256: 2f591d4ea919e81f0094c32f5901dbb3afad39a8d8de5c59ea9029d2d3a49ccc
- Earlier wording “March 2024 release” was an unverified legacy label and is not used for the frozen release. No official release file name was preserved in the project metadata; the date above is documented from the raw file mtime and the max record-update date.
- Primary ClinVar fields used: AlleleID/VariationID, clinical significance, review status, LastEvaluated, gene, HGVS/protein change.
- Record-level deduplication audit is in Supplementary Table S9 and data/processed/dedup_v1/*_id_map_*.csv.

## Frozen dedup inputs

From data/processed/dedup_v1/frozen_manifest_v1.json:

- features_scored.csv SHA-256: 42b84667f3e5de0be3519a623d9dbfb23ecac8c4045a123236da93d2fe43b3ee
- features_pangene_v2.csv SHA-256: 75d0fc9719f384efec95ddf3980e568879130ee0de8bea0ccf24512eb2931acf
- 644 high-confidence BRCA1/2 records → 630 unique protein variants; 986 pan-gene records → 797 unique variants.
- Dedup rule: Gene + AA_Change; keep highest Review_score; tie-break smallest numeric ClinVar ID, then earliest row. Seven BRCA duplicate groups differed only in Review_score (4 vs 3); no label or feature conflicts.
- Output SHA-256 hashes for features_brca_dedup_v1.csv, features_pangene_dedup_v1.csv, clinvar_id_map_brca_v1.csv, clinvar_id_map_pangene_v1.csv are in the same manifest.

## Other public data sources (as documented in the manuscript)

| Source | Release / identifier |
|---|---|
| TCGA pan-cancer | MC3 mutation-calling pipeline (version 1.0), GDC portal https://portal.gdc.cancer.gov/ |
| COSMIC | version 95, https://cancer.sanger.ac.uk/cosmic |
| GDSC2 | release 8.4, https://www.cancerrxgene.org/ (olaparib IC50; usable if finite ≤100 μM) |
| AlphaMissense | official hg38 predictions, https://storage.googleapis.com/dm_alphamissense/ |
| AlphaFold Protein Structure Database | UniProt P38398 (BRCA1) and P51587 (BRCA2) |
| PDB structures for FoldX | 1JNX (BRCA1 BRCT), 1JM7 (BRCA1 RING), 1N0W (BRCA2 BRC4) |
| FoldX | 5.1 BuildModel after RepairPDB, five runs per variant; binaries not redistributed |
| Reference | UniProt / InterPro domain definitions as detailed in the manuscript and Supplementary Table S8 |

## Data availability in the archive

- All processed data required for the frozen analyses are included under data/processed/ (13 MB). Raw ClinVar TSV (419 MB) and other raw public data are not redistributed because they are already available from the sources above.
- FoldX 5.1 is not redistributed. Only calling scripts and BuildModel output tables are included.
- The complete result set for the dedup_v1 analyses is under results/dedup_v1_rerun/.
