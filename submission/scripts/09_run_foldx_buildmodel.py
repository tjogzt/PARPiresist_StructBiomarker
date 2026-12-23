#!/usr/bin/env python3
"""Run FoldX 5.1 BuildModel for ordered-region BRCA variants and parse mean/SD.

Author: Research Team (refactor)
Created: 2026-12-20
Inputs: results/intermediate/processed/features_scored.csv; features_172_variants.csv;
        user-supplied FoldX 5.1 binary, optional molecules directory and pre-repaired PDB files
        (1JNX_Repair.pdb, 1JM7_Repair.pdb, 1N0W_Repair.pdb) configured under foldx.*.
Outputs: results/intermediate/processed/foldx_buildmodel_ordered_results.csv and foldx_buildmodel_172_results.csv.
Usage: python3 scripts/09_run_foldx_buildmodel.py --config config/config.yaml [--dry-run]
License note: FoldX is third-party software and is NOT redistributed. Users must obtain FoldX 5.1
and place the binary/resources under the configured directory (see README.md).
Rotabase note: FoldX 5 manages its rotamer library internally when rotabase.txt is absent. If a
rotabase.txt is supplied it is linked into each task directory; otherwise the verified v5 binary
runs without that file. The molecules directory is linked when present.
"""
import argparse, os, re, shutil, subprocess
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
import pandas as pd
import numpy as np
import importlib

_common = importlib.import_module("01_common_utilities")
load_config = _common.load_config
add_config_argument = _common.add_config_argument
output_path = _common.output_path

AA3 = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
}


def to1(x):
    x = str(x).strip().upper()
    return AA3.get(x, x if len(x) == 1 else x)


def map_struct(gene, pos, structures):
    if gene == "BRCA1":
        if 1649 <= pos <= 1859:
            return "1JNX"
        if 1 <= pos <= 103:
            return "1JM7"
    if gene == "BRCA2" and 1519 <= pos <= 1551:
        return "1N0W"
    return None


def run_one(task, foldx_dir, foldx_bin, work_root, structures):
    gene, pos, ref1, alt1 = task
    pdbid = map_struct(gene, pos, structures)
    if pdbid is None:
        return (gene, pos, ref1, alt1, None, None, "no_structure")
    info = structures[pdbid]
    tag = f"{gene}_{pos}_{ref1}_{alt1}"
    wd = work_root / tag
    if wd.exists():
        shutil.rmtree(wd)
    wd.mkdir(parents=True)
    # FoldX 5 uses its built-in rotamer library when rotabase.txt is absent; link user resources when present.
    if (foldx_dir / "rotabase.txt").is_file():
        os.symlink(foldx_dir / "rotabase.txt", wd / "rotabase.txt")
    if (foldx_dir / "molecules").is_dir():
        os.symlink(foldx_dir / "molecules", wd / "molecules")
    shutil.copy(foldx_dir / info["pdb"], wd / info["pdb"])
    (wd / "individual_list.txt").write_text(f"{ref1}{info['chain']}{pos}{alt1};\n")
    try:
        r = subprocess.run(
            [
                str(foldx_bin),
                "--command=BuildModel",
                f"--pdb={info['pdb']}",
                "--mutant-file=individual_list.txt",
                "--numberOfRuns=5",
                "--out-pdb=false",
            ],
            cwd=wd,
            capture_output=True,
            text=True,
            timeout=900,
        )
        avg = wd / f"Average_{pdbid}_Repair.fxout"
        if not avg.exists():
            avg = wd / f"Average_{info['pdb'].replace('.pdb', '')}.fxout"
        if not avg.exists():
            return (gene, pos, ref1, alt1, None, None, f"no_average_rc{r.returncode}")
        lines = avg.read_text().splitlines()
        hdr = next((i for i, l in enumerate(lines) if l.startswith("Pdb\tSD\ttotal energy")), None)
        if hdr is None:
            return (gene, pos, ref1, alt1, None, None, "no_header")
        row = lines[hdr + 1].split("\t")
        ddg, sd = float(row[2]), float(row[1])
        if not np.isfinite(ddg):
            return (gene, pos, ref1, alt1, None, None, "nonfinite")
        return (gene, pos, ref1, alt1, ddg, sd, "no_average_rc255" if False else "ok")
    except subprocess.TimeoutExpired:
        return (gene, pos, ref1, alt1, None, None, "timeout")
    except Exception as e:
        return (gene, pos, ref1, alt1, None, None, f"error:{type(e).__name__}:{str(e)[:80]}")
    finally:
        for f in ("1JNX_Repair.pdb", "1JM7_Repair.pdb", "1N0W_Repair.pdb"):
            p = wd / f
            if p.exists():
                p.unlink()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    add_config_argument(ap)
    ap.add_argument(
        "--dry-run",
        action="store_true",
        help="validate inputs/structure mapping and print task counts without executing FoldX",
    )
    args = ap.parse_args()
    cfg = load_config(args.config)
    fs = output_path(cfg, "processed/features_scored.csv")
    f172 = output_path(cfg, "processed/features_172_variants.csv")
    if not fs.is_file() or not f172.is_file():
        raise SystemExit("ERROR: missing features_scored or features_172 (run 02/04 first)")
    fcfg = cfg["foldx"]
    eng = fcfg["engine"]
    structures = fcfg["structures"]

    def absrepo(p):
        return Path(p) if Path(p).is_absolute() else Path(cfg["_repo_root"]) / p

    foldx_dir = absrepo(eng["dir"])
    foldx_bin = foldx_dir / eng["binary"]
    work_root = Path(eng["work_dir"])
    d = pd.read_csv(fs)
    d["pdbid"] = [map_struct(g, int(p), structures) for g, p in zip(d.Gene, d.Position)]
    cov = d[d.pdbid.notna()].copy()
    cov["ref1"] = cov.Ref_AA.map(to1)
    cov["alt1"] = cov.Alt_AA.map(to1)
    tasks1 = list(
        cov[["Gene", "Position", "ref1", "alt1"]]
        .drop_duplicates()
        .itertuples(index=False, name=None)
    )
    d2 = pd.read_csv(f172)
    d2["pdbid"] = [map_struct(g, int(p), structures) for g, p in zip(d2.Gene, d2.Position)]
    c2 = d2[d2.pdbid.notna()].copy()
    parsed = c2.Mutation.map(lambda m: re.match(r"p\.([A-Z])(\d+)([A-Z])", str(m)))
    parsed = parsed.dropna()
    c2 = c2.loc[parsed.index].copy()
    c2["ref1"] = [m.group(1) for m in parsed]
    c2["pos2"] = [int(m.group(2)) for m in parsed]
    c2["alt1"] = [m.group(3) for m in parsed]
    tasks2 = list(
        c2[["Gene", "pos2", "ref1", "alt1"]].drop_duplicates().itertuples(index=False, name=None)
    )
    print(
        f"FoldX input mapping: 644-cohort tasks={len(tasks1)}; 172-cohort tasks={len(tasks2)}; binary={foldx_bin}"
    )
    if args.dry_run:
        print("dry-run OK: inputs and structure mapping valid; engine not executed")
        return
    # The executable is mandatory. External rotabase.txt is optional for FoldX 5; molecules is optional.
    if not foldx_bin.is_file() or not os.access(foldx_bin, os.X_OK):
        raise SystemExit(
            f"ERROR: executable FoldX binary not found under {foldx_dir}. Provide licensed FoldX 5.1 files per README (not redistributed)."
        )
    work_root.mkdir(parents=True, exist_ok=True)
    results = []
    with ProcessPoolExecutor(max_workers=int(eng["workers"])) as ex:
        futs = [ex.submit(run_one, t, foldx_dir, foldx_bin, work_root, structures) for t in tasks1]
        for f in as_completed(futs):
            results.append(f.result())
    res = pd.DataFrame(
        results, columns=["Gene", "Position", "ref1", "alt1", "foldx_ddg", "foldx_sd", "status"]
    )
    out1 = output_path(cfg, "processed/foldx_buildmodel_ordered_results.csv")
    res.to_csv(out1, index=False)
    print("644-cohort FoldX status:", res.status.value_counts().to_dict(), "->", out1)
    results2 = []
    with ProcessPoolExecutor(max_workers=int(eng["workers"])) as ex:
        futs = [ex.submit(run_one, t, foldx_dir, foldx_bin, work_root, structures) for t in tasks2]
        for f in as_completed(futs):
            results2.append(f.result())
    res2 = pd.DataFrame(
        results2, columns=["Gene", "Position", "ref1", "alt1", "foldx_ddg", "foldx_sd", "status"]
    )
    out2 = output_path(cfg, "processed/foldx_buildmodel_172_results.csv")
    res2.to_csv(out2, index=False)
    print("172-cohort FoldX status:", res2.status.value_counts().to_dict(), "->", out2)


if __name__ == "__main__":
    main()
