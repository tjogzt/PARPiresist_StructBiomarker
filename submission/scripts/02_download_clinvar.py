#!/usr/bin/env python3
"""Download/verify frozen external inputs for the core pipeline with pinned snapshot validation.

Author: Research Team (refactor)
Created: 2026-12-20
Inputs: config YAML; cached files under paths.data_dir or pinned NCBI ClinVar archive URL.
Outputs: results/intermediate/input_checksums.json (SHA-256 inventory); optional temp download check.
Usage: python3 scripts/02_download_clinvar.py --config config/config.yaml
       python3 scripts/02_download_clinvar.py --config config/config.yaml --download-raw-to <temporary_dir>/clinvar_snapshot.tsv.gz
A downloaded file whose SHA-256 differs from the pinned snapshot triggers an explicit WARNING and exit code 2; new data are never silently accepted.
"""
import argparse, hashlib, json, sys, urllib.request
from pathlib import Path
import importlib

_common = importlib.import_module("01_common_utilities")
load_config = _common.load_config
add_config_argument = _common.add_config_argument

REQUIRED = [
    ("clinvar_raw", "ClinVar raw tab-delimited snapshot (large; user-supplied/downloaded)"),
    ("clinvar_brca_highconf", "frozen BRCA high-confidence cohort (included in data/frozen)"),
    (
        "initial_cleaned_missense",
        "frozen initial-cohort structural table (included in data/frozen)",
    ),
    (
        "initial_mutations_input",
        "frozen initial-cohort corrected mutation list (included in data/frozen)",
    ),
    ("alpha_missense", "AlphaMissense BRCA1/2 TSV (included under source license)"),
    ("findlay_sge_xlsx", "Findlay SGE supplementary table (included under source terms)"),
    ("foldx_results_ordered", "frozen FoldX BuildModel ordered results"),
    ("foldx_results_172", "frozen FoldX BuildModel initial-cohort results"),
    ("gdsc2_truth_table", "curated frozen GDSC2 olaparib truth table"),
    ("gdsc2_rds", "full GDSC2 RDS (optional for B1/B2 figures; needed only to rerun 09)"),
]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def download(url: str, dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".download")
    req = urllib.request.Request(
        url, headers={"User-Agent": "PARPiresist-StructBiomarker/1.2.0-candidate"}
    )
    total = 0
    with urllib.request.urlopen(req, timeout=180) as r, tmp.open("wb") as out:
        declared = r.headers.get("Content-Length")
        while True:
            chunk = r.read(1 << 20)
            if not chunk:
                break
            out.write(chunk)
            total += len(chunk)
    if declared is not None and total != int(declared):
        tmp.unlink(missing_ok=True)
        raise RuntimeError(f"incomplete download: received {total} of {declared} bytes")
    if dest.suffix == ".gz":
        import gzip

        try:
            with gzip.open(tmp, "rb") as gz:
                while gz.read(1 << 20):
                    pass
        except Exception as e:
            tmp.unlink(missing_ok=True)
            raise RuntimeError(f"incomplete/corrupt gzip download: {e}")
    tmp.replace(dest)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    add_config_argument(ap)
    ap.add_argument(
        "--download-raw-to",
        default=None,
        help="download the pinned ClinVar archive to this temporary path and validate its SHA-256; does not modify staged data",
    )
    args = ap.parse_args()
    cfg = load_config(args.config)
    data_dir = Path(cfg["paths"]["data_dir"])
    clin = cfg["resources"]["clinvar"]
    url = clin["download_url"]
    expected = clin["expected_sha256"]
    if args.download_raw_to:
        dest = Path(args.download_raw_to).expanduser()
        print(f"Downloading pinned ClinVar snapshot: {url} -> {dest}")
        try:
            download(url, dest)
        except Exception as e:
            raise SystemExit(f"ERROR: ClinVar raw download failed: {e}")
        actual = sha256(dest)
        size = dest.stat().st_size
        print(f"Downloaded bytes={size} sha256={actual}")
        meta = {
            "url": url,
            "snapshot": clin["archive_snapshot"],
            "bytes": size,
            "sha256": actual,
            "expected_sha256": expected,
            "match": actual == expected,
        }
        dest.with_suffix(dest.suffix + ".meta.json").write_text(json.dumps(meta, indent=2) + "\n")
        if actual != expected:
            print(
                f"WARNING: VERSION DRIFT — downloaded snapshot SHA-256 {actual} differs from pinned curated snapshot {expected}. New data are NOT accepted silently; use the curated snapshot or explicitly re-curate.",
                file=sys.stderr,
            )
            sys.exit(2)
        print("VERIFIED: downloaded snapshot matches pinned SHA-256")
        return
    recs = {}
    for key, label in REQUIRED:
        p = Path(cfg["inputs"][key])
        p = p if p.is_absolute() else data_dir / p
        optional = key == "gdsc2_rds"
        if not p.is_file():
            if key == "clinvar_raw":
                print(f"MISSING {key}: attempting pinned download {url}")
                try:
                    download(url, p)
                except Exception as e:
                    raise SystemExit(
                        f"ERROR: required input {key} missing and download failed: {e}"
                    )
                if sha256(p) != expected:
                    p.unlink()
                    raise SystemExit(
                        "ERROR: downloaded ClinVar snapshot hash differs from pinned snapshot (version drift); not silently accepted"
                    )
            elif optional:
                print(
                    f"optional input {key} not present: {p} (B1/B2 figures use frozen gdsc2_truth_table; 09 requires complete RDS)"
                )
                continue
            else:
                raise SystemExit(f"ERROR: required input {key} missing: {p}")
        recs[key] = {"path": str(p), "bytes": p.stat().st_size, "sha256": sha256(p), "label": label}
        print(f"{key}: {p.stat().st_size} bytes sha256={recs[key]['sha256']}")
    out = Path(cfg["paths"]["intermediate_dir"]) / "input_checksums.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(recs, indent=2) + "\n")
    print("wrote", out)


if __name__ == "__main__":
    main()
