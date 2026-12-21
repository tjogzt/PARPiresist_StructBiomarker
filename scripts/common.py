#!/usr/bin/env python3
"""Shared utilities for PARPiresist_StructBiomarker v1.2.0-candidate.

Author: Research Team (refactor)
Created: 2026-12-20
Purpose: YAML configuration loading, path resolution, shared sequence-score matrices,
         domain/interface annotations and small I/O helpers.
Inputs: config YAML passed via --config (default config/config.yaml).
Outputs: none on import; helper functions return dicts/DataFrames/paths.
Usage: imported by pipeline scripts; run `python3 scripts/common.py --check-config`.
"""
from __future__ import annotations
import argparse
from pathlib import Path
import yaml

REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CONFIG = REPO_ROOT / "config" / "config.yaml"

# Pure constants: BLOSUM62 and Grantham matrices copied from the original frozen scorer.
# Source: BLOSUM62 (Henikoff & Henikoff) and Grantham (1974) Science 185:862-864.
BLOSUM62 = {
    ('A','A'):4,('A','R'):-1,('A','N'):-2,('A','D'):-2,('A','C'):0,('A','Q'):-1,('A','E'):-1,('A','G'):0,('A','H'):-2,('A','I'):-1,('A','L'):-1,('A','K'):-1,('A','M'):-1,('A','F'):-2,('A','P'):-1,('A','S'):1,('A','T'):0,('A','W'):-3,('A','Y'):-2,('A','V'):0,
    ('R','A'):-1,('R','R'):5,('R','N'):0,('R','D'):-2,('R','C'):-3,('R','Q'):1,('R','E'):0,('R','G'):-2,('R','H'):0,('R','I'):-3,('R','L'):-2,('R','K'):2,('R','M'):-1,('R','F'):-3,('R','P'):-2,('R','S'):-1,('R','T'):-1,('R','W'):-3,('R','Y'):-2,('R','V'):-3,
    ('N','A'):-2,('N','R'):0,('N','N'):6,('N','D'):1,('N','C'):-3,('N','Q'):0,('N','E'):0,('N','G'):0,('N','H'):1,('N','I'):-3,('N','L'):-3,('N','K'):0,('N','M'):-2,('N','F'):-3,('N','P'):-2,('N','S'):1,('N','T'):0,('N','W'):-4,('N','Y'):-2,('N','V'):-3,
    ('D','A'):-2,('D','R'):-2,('D','N'):1,('D','D'):6,('D','C'):-3,('D','Q'):0,('D','E'):2,('D','G'):-1,('D','H'):-1,('D','I'):-3,('D','L'):-4,('D','K'):-1,('D','M'):-3,('D','F'):-3,('D','P'):-1,('D','S'):0,('D','T'):-1,('D','W'):-4,('D','Y'):-3,('D','V'):-3,
    ('C','A'):0,('C','R'):-3,('C','N'):-3,('C','D'):-3,('C','C'):9,('C','Q'):-3,('C','E'):-4,('C','G'):-3,('C','H'):-3,('C','I'):-1,('C','L'):-1,('C','K'):-3,('C','M'):-1,('C','F'):-2,('C','P'):-3,('C','S'):-1,('C','T'):-1,('C','W'):-2,('C','Y'):-2,('C','V'):-1,
    ('Q','A'):-1,('Q','R'):1,('Q','N'):0,('Q','D'):0,('Q','C'):-3,('Q','Q'):5,('Q','E'):2,('Q','G'):-2,('Q','H'):0,('Q','I'):-3,('Q','L'):-2,('Q','K'):1,('Q','M'):0,('Q','F'):-3,('Q','P'):-1,('Q','S'):0,('Q','T'):-1,('Q','W'):-2,('Q','Y'):-1,('Q','V'):-2,
    ('E','A'):-1,('E','R'):0,('E','N'):0,('E','D'):2,('E','C'):-4,('E','Q'):2,('E','E'):5,('E','G'):-2,('E','H'):0,('E','I'):-3,('E','L'):-3,('E','K'):1,('E','M'):-2,('E','F'):-3,('E','P'):-1,('E','S'):0,('E','T'):-1,('E','W'):-3,('E','Y'):-2,('E','V'):-2,
    ('G','A'):0,('G','R'):-2,('G','N'):0,('G','D'):-1,('G','C'):-3,('G','Q'):-2,('G','E'):-2,('G','G'):6,('G','H'):-2,('G','I'):-4,('G','L'):-4,('G','K'):-2,('G','M'):-3,('G','F'):-3,('G','P'):-2,('G','S'):0,('G','T'):-2,('G','W'):-2,('G','Y'):-3,('G','V'):-3,
    ('H','A'):-2,('H','R'):0,('H','N'):1,('H','D'):-1,('H','C'):-3,('H','Q'):0,('H','E'):0,('H','G'):-2,('H','H'):8,('H','I'):-3,('H','L'):-3,('H','K'):-1,('H','M'):-2,('H','F'):-1,('H','P'):-2,('H','S'):-1,('H','T'):-2,('H','W'):-2,('H','Y'):2,('H','V'):-3,
    ('I','A'):-1,('I','R'):-3,('I','N'):-3,('I','D'):-3,('I','C'):-1,('I','Q'):-3,('I','E'):-3,('I','G'):-4,('I','H'):-3,('I','I'):4,('I','L'):2,('I','K'):-3,('I','M'):1,('I','F'):0,('I','P'):-3,('I','S'):-2,('I','T'):-1,('I','W'):-3,('I','Y'):-1,('I','V'):3,
    ('L','A'):-1,('L','R'):-2,('L','N'):-3,('L','D'):-4,('L','C'):-1,('L','Q'):-2,('L','E'):-3,('L','G'):-4,('L','H'):-3,('L','I'):2,('L','L'):4,('L','K'):-2,('L','M'):2,('L','F'):0,('L','P'):-3,('L','S'):-2,('L','T'):-1,('L','W'):-2,('L','Y'):-1,('L','V'):1,
    ('K','A'):-1,('K','R'):2,('K','N'):0,('K','D'):-1,('K','C'):-3,('K','Q'):1,('K','E'):1,('K','G'):-2,('K','H'):-1,('K','I'):-3,('K','L'):-2,('K','K'):5,('K','M'):-1,('K','F'):-3,('K','P'):-1,('K','S'):0,('K','T'):-1,('K','W'):-3,('K','Y'):-2,('K','V'):-2,
    ('M','A'):-1,('M','R'):-1,('M','N'):-2,('M','D'):-3,('M','C'):-1,('M','Q'):0,('M','E'):-2,('M','G'):-3,('M','H'):-2,('M','I'):1,('M','L'):2,('M','K'):-1,('M','M'):5,('M','F'):0,('M','P'):-2,('M','S'):-1,('M','T'):-1,('M','W'):-1,('M','Y'):-1,('M','V'):1,
    ('F','A'):-2,('F','R'):-3,('F','N'):-3,('F','D'):-3,('F','C'):-2,('F','Q'):-3,('F','E'):-3,('F','G'):-3,('F','H'):-1,('F','I'):0,('F','L'):0,('F','K'):-3,('F','M'):0,('F','F'):6,('F','P'):-4,('F','S'):-2,('F','T'):-2,('F','W'):1,('F','Y'):3,('F','V'):-1,
    ('P','A'):-1,('P','R'):-2,('P','N'):-2,('P','D'):-1,('P','C'):-3,('P','Q'):-1,('P','E'):-1,('P','G'):-2,('P','H'):-2,('P','I'):-3,('P','L'):-3,('P','K'):-1,('P','M'):-2,('P','F'):-4,('P','P'):7,('P','S'):-1,('P','T'):-1,('P','W'):-4,('P','Y'):-3,('P','V'):-2,
    ('S','A'):1,('S','R'):-1,('S','N'):1,('S','D'):0,('S','C'):-1,('S','Q'):0,('S','E'):0,('S','G'):0,('S','H'):-1,('S','I'):-2,('S','L'):-2,('S','K'):0,('S','M'):-1,('S','F'):-2,('S','P'):-1,('S','S'):4,('S','T'):1,('S','W'):-3,('S','Y'):-2,('S','V'):-2,
    ('T','A'):0,('T','R'):-1,('T','N'):0,('T','D'):-1,('T','C'):-1,('T','Q'):-1,('T','E'):-1,('T','G'):-2,('T','H'):-2,('T','I'):-1,('T','L'):-1,('T','K'):-1,('T','M'):-1,('T','F'):-2,('T','P'):-1,('T','S'):1,('T','T'):5,('T','W'):-2,('T','Y'):-2,('T','V'):0,
    ('W','A'):-3,('W','R'):-3,('W','N'):-4,('W','D'):-4,('W','C'):-2,('W','Q'):-2,('W','E'):-3,('W','G'):-2,('W','H'):-2,('W','I'):-3,('W','L'):-2,('W','K'):-3,('W','M'):-1,('W','F'):1,('W','P'):-4,('W','S'):-3,('W','T'):-2,('W','W'):11,('W','Y'):2,('W','V'):-3,
    ('Y','A'):-2,('Y','R'):-2,('Y','N'):-2,('Y','D'):-3,('Y','C'):-2,('Y','Q'):-1,('Y','E'):-2,('Y','G'):-3,('Y','H'):2,('Y','I'):-1,('Y','L'):-1,('Y','K'):-2,('Y','M'):-1,('Y','F'):3,('Y','P'):-3,('Y','S'):-2,('Y','T'):-2,('Y','W'):2,('Y','Y'):7,('Y','V'):-1,
    ('V','A'):0,('V','R'):-3,('V','N'):-3,('V','D'):-3,('V','C'):-1,('V','Q'):-2,('V','E'):-2,('V','G'):-3,('V','H'):-3,('V','I'):3,('V','L'):1,('V','K'):-2,('V','M'):1,('V','F'):-1,('V','P'):-2,('V','S'):-2,('V','T'):0,('V','W'):-3,('V','Y'):-1,('V','V'):4,
}

# Grantham distance matrix (1-letter codes)
# Values from Grantham (1974) Science 185:862-864
GRANTHAM = {
    ('A','A'):0,('A','R'):112,('A','N'):111,('A','D'):126,('A','C'):195,('A','Q'):91,('A','E'):107,('A','G'):60,('A','H'):86,('A','I'):94,('A','L'):96,('A','K'):106,('A','M'):84,('A','F'):113,('A','P'):27,('A','S'):99,('A','T'):58,('A','W'):148,('A','Y'):112,('A','V'):64,
    ('R','A'):112,('R','R'):0,('R','N'):86,('R','D'):96,('R','C'):180,('R','Q'):43,('R','E'):54,('R','G'):125,('R','H'):29,('R','I'):97,('R','L'):102,('R','K'):26,('R','M'):91,('R','F'):97,('R','P'):103,('R','S'):110,('R','T'):71,('R','W'):101,('R','Y'):77,('R','V'):96,
    ('N','A'):111,('N','R'):86,('N','N'):0,('N','D'):23,('N','C'):139,('N','Q'):46,('N','E'):42,('N','G'):80,('N','H'):68,('N','I'):149,('N','L'):153,('N','K'):94,('N','M'):142,('N','F'):158,('N','P'):91,('N','S'):46,('N','T'):65,('N','W'):174,('N','Y'):143,('N','V'):133,
    ('D','A'):126,('D','R'):96,('D','N'):23,('D','D'):0,('D','C'):154,('D','Q'):61,('D','E'):45,('D','G'):94,('D','H'):81,('D','I'):168,('D','L'):172,('D','K'):101,('D','M'):160,('D','F'):177,('D','P'):108,('D','S'):65,('D','T'):85,('D','W'):181,('D','Y'):160,('D','V'):152,
    ('C','A'):195,('C','R'):180,('C','N'):139,('C','D'):154,('C','C'):0,('C','Q'):154,('C','E'):170,('C','G'):159,('C','H'):174,('C','I'):198,('C','L'):198,('C','K'):202,('C','M'):196,('C','F'):205,('C','P'):169,('C','S'):112,('C','T'):149,('C','W'):215,('C','Y'):194,('C','V'):192,
    ('Q','A'):91,('Q','R'):43,('Q','N'):46,('Q','D'):61,('Q','C'):154,('Q','Q'):0,('Q','E'):29,('Q','G'):87,('Q','H'):24,('Q','I'):109,('Q','L'):113,('Q','K'):53,('Q','M'):101,('Q','F'):116,('Q','P'):76,('Q','S'):68,('Q','T'):42,('Q','W'):130,('Q','Y'):99,('Q','V'):96,
    ('E','A'):107,('E','R'):54,('E','N'):42,('E','D'):45,('E','C'):170,('E','Q'):29,('E','E'):0,('E','G'):98,('E','H'):40,('E','I'):134,('E','L'):138,('E','K'):56,('E','M'):126,('E','F'):140,('E','P'):93,('E','S'):80,('E','T'):65,('E','W'):152,('E','Y'):122,('E','V'):121,
    ('G','A'):60,('G','R'):125,('G','N'):80,('G','D'):94,('G','C'):159,('G','Q'):87,('G','E'):98,('G','G'):0,('G','H'):98,('G','I'):135,('G','L'):138,('G','K'):127,('G','M'):127,('G','F'):153,('G','P'):42,('G','S'):56,('G','T'):59,('G','W'):184,('G','Y'):147,('G','V'):109,
    ('H','A'):86,('H','R'):29,('H','N'):68,('H','D'):81,('H','C'):174,('H','Q'):24,('H','E'):40,('H','G'):98,('H','H'):0,('H','I'):94,('H','L'):99,('H','K'):32,('H','M'):87,('H','F'):100,('H','P'):77,('H','S'):89,('H','T'):47,('H','W'):115,('H','Y'):83,('H','V'):84,
    ('I','A'):94,('I','R'):97,('I','N'):149,('I','D'):168,('I','C'):198,('I','Q'):109,('I','E'):134,('I','G'):135,('I','H'):94,('I','I'):0,('I','L'):5,('I','K'):102,('I','M'):10,('I','F'):21,('I','P'):95,('I','S'):142,('I','T'):89,('I','W'):61,('I','Y'):33,('I','V'):29,
    ('L','A'):96,('L','R'):102,('L','N'):153,('L','D'):172,('L','C'):198,('L','Q'):113,('L','E'):138,('L','G'):138,('L','H'):99,('L','I'):5,('L','L'):0,('L','K'):107,('L','M'):15,('L','F'):22,('L','P'):98,('L','S'):145,('L','T'):92,('L','W'):61,('L','Y'):36,('L','V'):32,
    ('K','A'):106,('K','R'):26,('K','N'):94,('K','D'):101,('K','C'):202,('K','Q'):53,('K','E'):56,('K','G'):127,('K','H'):32,('K','I'):102,('K','L'):107,('K','K'):0,('K','M'):95,('K','F'):102,('K','P'):103,('K','S'):121,('K','T'):78,('K','W'):110,('K','Y'):85,('K','V'):97,
    ('M','A'):84,('M','R'):91,('M','N'):142,('M','D'):160,('M','C'):196,('M','Q'):101,('M','E'):126,('M','G'):127,('M','H'):87,('M','I'):10,('M','L'):15,('M','K'):95,('M','M'):0,('M','F'):28,('M','P'):87,('M','S'):135,('M','T'):81,('M','W'):67,('M','Y'):36,('M','V'):21,
    ('F','A'):113,('F','R'):97,('F','N'):158,('F','D'):177,('F','C'):205,('F','Q'):116,('F','E'):140,('F','G'):153,('F','H'):100,('F','I'):21,('F','L'):22,('F','K'):102,('F','M'):28,('F','F'):0,('F','P'):114,('F','S'):155,('F','T'):103,('F','W'):40,('F','Y'):22,('F','V'):50,
    ('P','A'):27,('P','R'):103,('P','N'):91,('P','D'):108,('P','C'):169,('P','Q'):76,('P','E'):93,('P','G'):42,('P','H'):77,('P','I'):95,('P','L'):98,('P','K'):103,('P','M'):87,('P','F'):114,('P','P'):0,('P','S'):74,('P','T'):38,('P','W'):147,('P','Y'):110,('P','V'):68,
    ('S','A'):99,('S','R'):110,('S','N'):46,('S','D'):65,('S','C'):112,('S','Q'):68,('S','E'):80,('S','G'):56,('S','H'):89,('S','I'):142,('S','L'):145,('S','K'):121,('S','M'):135,('S','F'):155,('S','P'):74,('S','S'):0,('S','T'):58,('S','W'):177,('S','Y'):144,('S','V'):124,
    ('T','A'):58,('T','R'):71,('T','N'):65,('T','D'):85,('T','C'):149,('T','Q'):42,('T','E'):65,('T','G'):59,('T','H'):47,('T','I'):89,('T','L'):92,('T','K'):78,('T','M'):81,('T','F'):103,('T','P'):38,('T','S'):58,('T','T'):0,('T','W'):128,('T','Y'):92,('T','V'):69,
    ('W','A'):148,('W','R'):101,('W','N'):174,('W','D'):181,('W','C'):215,('W','Q'):130,('W','E'):152,('W','G'):184,('W','H'):115,('W','I'):61,('W','L'):61,('W','K'):110,('W','M'):67,('W','F'):40,('W','P'):147,('W','S'):177,('W','T'):128,('W','W'):0,('W','Y'):37,('W','V'):88,
    ('Y','A'):112,('Y','R'):77,('Y','N'):143,('Y','D'):160,('Y','C'):194,('Y','Q'):99,('Y','E'):122,('Y','G'):147,('Y','H'):83,('Y','I'):33,('Y','L'):36,('Y','K'):85,('Y','M'):36,('Y','F'):22,('Y','P'):110,('Y','S'):144,('Y','T'):92,('Y','W'):37,('Y','Y'):0,('Y','V'):55,
    ('V','A'):64,('V','R'):96,('V','N'):133,('V','D'):152,('V','C'):192,('V','Q'):96,('V','E'):121,('V','G'):109,('V','H'):84,('V','I'):29,('V','L'):32,('V','K'):97,('V','M'):21,('V','F'):50,('V','P'):68,('V','S'):124,('V','T'):69,('V','W'):88,('V','Y'):55,('V','V'):0,
}

# AA 3-letter to 1-letter
AA_3TO1 = {'Ala':'A','Arg':'R','Asn':'N','Asp':'D','Cys':'C','Gln':'Q','Glu':'E',
           'Gly':'G','His':'H','Ile':'I','Leu':'L','Lys':'K','Met':'M','Phe':'F',
           'Pro':'P','Ser':'S','Thr':'T','Trp':'W','Tyr':'Y','Val':'V'}



def load_config(path: str | Path | None = None) -> dict:
    """Load YAML config and resolve all path settings relative to the repository root."""
    cfg_path = Path(path).expanduser().resolve() if path else DEFAULT_CONFIG
    if not cfg_path.is_file():
        raise FileNotFoundError(f"Config not found: {cfg_path}")
    with cfg_path.open() as fh:
        cfg = yaml.safe_load(fh)
    if not isinstance(cfg, dict):
        raise ValueError(f"Config must be a mapping: {cfg_path}")
    cfg["_config_path"] = str(cfg_path)
    cfg["_repo_root"] = str(REPO_ROOT)
    paths = cfg.setdefault("paths", {})
    for key in ("data_dir", "results_dir", "figures_dir", "tables_dir", "intermediate_dir", "scratch_dir"):
        val = paths.get(key)
        if val is not None and not Path(val).is_absolute():
            paths[key] = str((REPO_ROOT / val).resolve())
    if "foldx" in cfg and cfg["foldx"].get("engine", {}).get("work_dir"):
        wd = cfg["foldx"]["engine"]["work_dir"]
        if not Path(wd).is_absolute():
            cfg["foldx"]["engine"]["work_dir"] = str((REPO_ROOT / wd).resolve())
    return cfg


def ensure_dirs(cfg: dict) -> None:
    """Create configured writable output directories."""
    for key in ("results_dir", "figures_dir", "tables_dir", "intermediate_dir", "scratch_dir"):
        if cfg["paths"].get(key):
            Path(cfg["paths"][key]).mkdir(parents=True, exist_ok=True)


def input_path(cfg: dict, key: str) -> Path:
    """Resolve a configured input path (inputs.<key>) relative to paths.data_dir."""
    rel = cfg["inputs"][key]
    p = Path(rel)
    return p if p.is_absolute() else Path(cfg["paths"]["data_dir"]) / p


def output_path(cfg: dict, key: str) -> Path:
    """Return an intermediate output path under paths.intermediate_dir/<key>."""
    p = Path(cfg["paths"]["intermediate_dir"]) / key
    p.parent.mkdir(parents=True, exist_ok=True)
    return p


AA1TO3 = {v: k for k, v in AA_3TO1.items()}


def aa3_to_aa1(aa: str) -> str:
    """Convert a three-letter amino-acid code to one-letter code (identity if already one-letter)."""
    aa = str(aa).strip()
    return AA_3TO1.get(aa, aa.upper() if len(aa) == 1 else aa)


def sequence_scores(ref3: str, alt3: str, cfg: dict) -> tuple[float, float, float]:
    """Return (BLOSUM62, Grantham, Combined_score) using config formula constants."""
    r, a = aa3_to_aa1(ref3), aa3_to_aa1(alt3)
    bl = float(BLOSUM62.get((r, a), float("nan")))
    gr = float(GRANTHAM.get((r, a), float("nan")))
    c = cfg["features"]["combined_score"]
    combined = c["blosum_sign"] * bl + gr / float(c["grantham_divisor"])
    return bl, gr, combined


def get_domain(gene: str, pos: int, cfg: dict) -> tuple[str, int]:
    """Return (domain label, domain importance) for BRCA1/2 using config boundaries."""
    pos = int(pos)
    dom = cfg["domains"]
    if gene == "BRCA1":
        for name, (lo, hi) in dom["brca1"].items():
            if int(lo) <= pos <= int(hi):
                imp = dom["importance_rules"]["BRCA1"].get(name, 0)
                if name.startswith("BRCT"):
                    imp = dom["importance_rules"]["BRCA1"].get("BRCT", imp)
                return name, int(imp)
        return "Other", int(dom["importance_rules"]["BRCA1"].get("Other", 0))
    if gene == "BRCA2":
        for name, (lo, hi) in dom["brca2"].items():
            if int(lo) <= pos <= int(hi):
                if name.startswith("OB"):
                    return "DBD", int(dom["importance_rules"]["BRCA2"].get("OB", 3))
                if name.startswith("BRC"):
                    return name, int(dom["importance_rules"]["BRCA2"].get("BRC", 1))
                return name, int(dom["importance_rules"]["BRCA2"].get(name, 0))
        return "Other", int(dom["importance_rules"]["BRCA2"].get("Other", 0))
    return "Unknown", 0


def is_functional_domain(gene: str, pos: int, cfg: dict) -> int:
    return int(get_domain(gene, pos, cfg)[0] != "Other")


def is_ppi_interface(gene: str, pos: int, cfg: dict) -> tuple[int, str]:
    """Return (is_interface, partner) from the unified training interface intervals."""
    pos = int(pos)
    itf = cfg["domains"]["interfaces"]
    if gene == "BRCA1":
        lo, hi = itf["BRCA1_BARD1"]
        return (1, "BARD1") if int(lo) <= pos <= int(hi) else (0, "None")
    if gene == "BRCA2":
        lo, hi = itf["BRCA2_DSS1"]
        if int(lo) <= pos <= int(hi):
            return 1, "DSS1"
        for lo, hi in itf["BRCA2_RAD51_BRC_repeats"]:
            if int(lo) <= pos <= int(hi):
                return 1, "RAD51"
    return 0, "None"


def get_pan_gene_domain(gene: str, pos: int, cfg: dict) -> tuple[str, int, int]:
    """Return (domain, importance, in_domain) for any HRD-panel gene."""
    if gene in ("BRCA1", "BRCA2"):
        name, imp = get_domain(gene, pos, cfg)
        return name, imp, int(name != "Other")
    dom = cfg["domains"]
    for name, (lo, hi) in dom.get("pan_gene", {}).get(gene, {}).items():
        if int(lo) <= int(pos) <= int(hi):
            rules = dom["importance_rules"]["pan_gene"]
            imp = rules.get(name, rules.get("default_in_domain", 1))
            for token, score in rules.items():
                if token == "default_in_domain":
                    continue
                if token in name:
                    imp = score
                    break
            return name, int(imp), 1
    return "Other", 0, 0


def add_config_argument(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--config", default=str(DEFAULT_CONFIG), help="Path to YAML config")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Validate and display resolved configuration.")
    add_config_argument(ap)
    args = ap.parse_args()
    c = load_config(args.config)
    print("config:", c["_config_path"])
    for k in ("data_dir", "results_dir", "figures_dir", "tables_dir", "intermediate_dir"):
        print(k, "=", c["paths"][k])
