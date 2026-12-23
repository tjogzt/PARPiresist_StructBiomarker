# AlphaMissense data licence notice (separate from code MIT licence)

**Applies only to:** `data/frozen/AlphaMissense_BRCA1_BRCA2.tsv.gz` (the frozen BRCA1/BRCA2 subset TSV, SHA-256 `23f006b6aaa5e49869cdaf25e3ccf6f73e2ccd114bda1b21d90df69d08995344`).

- **Source:** AlphaMissense dataset (Cheng J. et al., *Science* 2023, DOI: 10.1126/science.adg7492; AlphaMissense Zenodo record 10809263, https://zenodo.org/records/10809263). This file is a subset restricted to UniProt P38398 (BRCA1) and P51587 (BRCA2); scores/classes are copied without numerical modification, stored as a gzipped TSV.
- **Data licence:** Creative Commons Attribution-NonCommercial-ShareAlike 4.0 International (**CC BY-NC-SA 4.0**), https://creativecommons.org/licenses/by-nc-sa/4.0/legalcode. The AlphaMissense dataset is distributed under these terms by its providers; this repository does not relicense it.
- **Attribution:** AlphaMissense (Cheng et al., 2023) — source data from the AlphaMissense release, subset to BRCA1/2 for this project.
- **What this means for use:** You may share/adapt the AlphaMissense data only for non-commercial purposes, with appropriate attribution, and any adapted/material distribution must be shared under the same CC BY-NC-SA 4.0 terms. This notice does not assert that AlphaMissense is fit for clinical use; it is research data only.
- **Separation from code licence:** The repository's **MIT licence (`LICENSE`) applies only to the project's source code and documentation**, not to `data/frozen/AlphaMissense_BRCA1_BRCA2.tsv.gz`. Other frozen data files retain their own source terms as listed in `data/frozen/MANIFEST.tsv` and `docs/input_manifest.md`. Do not describe the AlphaMissense file as MIT-licensed.

For a clean redistribution with a single licence, omit this TSV from the data package and re-obtain AlphaMissense from its official source under its own terms; the code does not embed fallback values.
