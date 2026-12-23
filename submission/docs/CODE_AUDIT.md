# Code comment and literal audit (2026-12-22)

## Header metadata coverage

All 41 code files in `scripts/` have an English header containing: purpose, author, creation date, inputs, outputs and usage. Python uses module docstrings; R uses leading comment metadata. New comments added in this pass are English only.

## Static checks

- Python: `python3 -m py_compile scripts/*.py` passes; `python3 -m pyflakes scripts/*.py` reported no issues after cleanup.
- R: `parse(file=f)` succeeds for all 13 `.R` scripts.
- Runtime: all executed B1+B2 stages exit 0; canonical validator passes 39/39. Optional steps 09 (FoldX, actual licensed engine via Rosetta; exit 0 in 907.93 s) and 10 (complete ORCESTRA RDS; exit 0 in 16.15 s) also executed and validated against frozen outputs on 2026-12-22.

## Literal classes deliberately retained

1. **Algorithmic literals** — indexing, zero/one bounds, small control-flow constants, HTTP status codes, timeout defaults already in config where business-relevant. These are not data/config values.
2. **Golden regression expectations** — `41_validate_canonical_numbers.py` contains reference AUCs/counts used as explicit test oracle assertions. They are validation targets, not data read by analysis code; moving them to config would allow silently changing both expected and observed values.
3. **Presentation literals** — font sizes, line widths, panel heights, PDF dimensions and axis breaks in plotting scripts. They affect visual layout, not analytic choices; figure dimensions in config are used where scripts already reference them. Moving all styling literals is a future cosmetic refactor and is not required for data integrity.
4. **Frozen curation counts** — `figures.qc_flow` counts remain in config with provenance note; they are not synthetic data.

No mock, simulated, random-fabricated or placeholder datasets were found in the released pipeline scripts. All actual analysis inputs come from `data/frozen/` or verified external sources listed in the configuration register.
