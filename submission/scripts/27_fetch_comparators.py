#!/usr/bin/env python3
"""Fetch REVEL, BayesDel(add_af), ClinPred, EVE from MyVariant.info (dbNSFP) for BRCA630 and/or primary SGE variants.

Author: Research Team (refactor)
Created: 2026-12-20
Inputs: frozen BRCA highconf; dedup features; Findlay SGE xlsx.
Outputs: results/intermediate/enhance_004/comparator_scores_raw.csv; results/intermediate/enhance_005/{sge_primary_record_scores,sge_primary_comparator_scores_by_protein}.csv.
Usage: python3 scripts/27_fetch_comparators.py --config config/config.yaml [--dataset all|brca630|sge]
Network failures after retries exit non-zero. Frozen caches are never read as a substitute for a new fetch.
"""
import argparse, re, time
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np, pandas as pd, requests
import importlib

_common = importlib.import_module("01_common_utilities")
load_config = _common.load_config
add_config_argument = _common.add_config_argument
input_path = _common.input_path
output_path = _common.output_path
AA1TO3 = _common.AA1TO3

API = "https://myvariant.info/v1"
FIELDS = "dbsnp.rsid,dbnsfp.revel,dbnsfp.bayesdel,dbnsfp.clinpred,dbnsfp.eve,dbnsfp.alphamissense"


def scalar(x):
    if x is None:
        return np.nan
    if isinstance(x, list):
        vals = [v for v in x if isinstance(v, (int, float)) and not pd.isna(v)]
        return float(np.max(vals)) if vals else np.nan
    try:
        return float(x)
    except Exception:
        return np.nan


def fetch_brca(cfg):
    c = pd.read_csv(input_path(cfg, "clinvar_brca_highconf"))
    b = pd.read_csv(output_path(cfg, "dedup_v1/features_brca_dedup_v1.csv"))
    c = c[c.ClinVar_ID.astype(str).isin(b.ClinVar_ID.astype(str))].copy()
    c["rs"] = "rs" + c.RS_ID.astype(str)
    print(
        "n variants",
        len(c),
        "SNV",
        int(((c.Ref.str.len() == 1) & (c.Alt.str.len() == 1)).sum()),
        flush=True,
    )

    def fetch(row):
        rs, ref, alt = row.rs, str(row.Ref), str(row.Alt)
        out = {
            "Gene": row.Gene,
            "AA_Change": row.AA_Change,
            "ClinVar_ID": str(row.ClinVar_ID),
            "RS_ID": str(row.RS_ID),
            "Ref": ref,
            "Alt": alt,
            "Label": int(
                str(row.Label).strip().lower()
                in ["pathogenic", "likely pathogenic", "pathogenic/likely pathogenic"]
            ),
            "query_rs": rs,
        }
        try:
            r = None
            for attempt in range(3):
                try:
                    r = requests.get(
                        f"{API}/variant/{rs}",
                        params={"assembly": "hg19", "fields": FIELDS},
                        timeout=45,
                    )
                    if r.status_code == 200 or r.status_code == 404:
                        break
                    if r.status_code not in (429, 500, 502, 503, 504):
                        raise RuntimeError(f"HTTP {r.status_code}")
                except requests.RequestException:
                    if attempt == 2:
                        raise
                time.sleep(2 * (attempt + 1))
            if r is None:
                raise RuntimeError("no response after retries")
            if r.status_code == 404:
                out["error"] = "HTTP 404"
                return out  # per-variant no record (rs=-1/non-SNV); not a service failure
            if r.status_code != 200:
                raise RuntimeError(f"HTTP {r.status_code}")
            js = r.json()
            hits = js if isinstance(js, list) else [js]
            match = None
            for h in hits:
                if str(h.get("_id", "")).endswith(f"{ref}>{alt}"):
                    match = h
                    break
            out["n_hits"] = len(hits)
            out["n_dbnsfp_hits"] = sum(1 for h in hits if h.get("dbnsfp"))
            out["matched_allele"] = match is not None
            h = match if match is not None else next((x for x in hits if x.get("dbnsfp")), None)
            if h is None:
                return out
            out["_id"] = h.get("_id")
            db = h.get("dbnsfp", {})
            out["REVEL"] = scalar(
                (db.get("revel") or {}).get("score") if isinstance(db.get("revel"), dict) else None
            )
            out["BayesDel"] = scalar(
                ((db.get("bayesdel") or {}).get("add_af") or {}).get("score")
                if isinstance(db.get("bayesdel"), dict)
                else None
            )
            out["ClinPred"] = scalar(
                (db.get("clinpred") or {}).get("score")
                if isinstance(db.get("clinpred"), dict)
                else None
            )
            out["EVE"] = scalar(
                (db.get("eve") or {}).get("score") if isinstance(db.get("eve"), dict) else None
            )
            return out
        except Exception as e:
            out["error"] = f"{type(e).__name__}:{str(e)[:100]}"
            return out

    rows = []
    with ThreadPoolExecutor(max_workers=int(cfg["comparators"].get("workers", 6))) as ex:
        futs = [ex.submit(fetch, row) for row in c.itertuples(index=False)]
        for i, f in enumerate(as_completed(futs)):
            rows.append(f.result())
    df = pd.DataFrame(rows).sort_values(["Gene", "AA_Change"])
    if "error" in df.columns and (df.error.notna() & (df.error != "HTTP 404")).any():
        raise SystemExit(f"ERROR: MyVariant request failures: {df.error.value_counts().to_dict()}")
    dest = output_path(cfg, "enhance_004/comparator_scores_raw.csv")
    df.to_csv(dest, index=False)
    print(
        "brca630 fetched rows",
        len(df),
        "coverage:",
        {k: int(df[k].notna().sum()) for k in ["REVEL", "BayesDel", "ClinPred", "EVE"]},
        "->",
        dest,
    )


def fetch_sge(cfg):
    d = pd.read_excel(
        input_path(cfg, "findlay_sge_xlsx"), header=int(cfg["sge"]["excel_header_row"])
    )
    m = (
        d[
            (d["consequence"].astype(str).str.strip() == cfg["sge"]["consequence"])
            & d["protein_variant"].notna()
        ]
        .copy()
        .reset_index(drop=True)
    )

    def conv(pv):
        mm = re.match(r"^p\.([A-Z])(\d+)([A-Z])$", str(pv))
        a, pos, b = mm.groups()
        return f"p.{AA1TO3[a]}{pos}{AA1TO3[b]}"

    m["AA_Change"] = m.protein_variant.map(conv)
    sge = pd.read_csv(output_path(cfg, "enhance_004/sge_predictions.csv"))
    prim = sge[(~sge.in_630) & (sge.func_class_source.isin(["FUNC", "LOF"]))].copy()
    pset = set(prim.AA_Change)
    m = m[m.AA_Change.isin(pset)].copy().reset_index(drop=True)
    m["vid"] = (
        "chr"
        + m["chromosome"].astype(str)
        + ":g."
        + m["position (hg19)"].astype(int).astype(str)
        + m["reference"].astype(str)
        + ">"
        + m["alt"].astype(str)
    )
    print(
        "SGE primary protein variants",
        len(prim),
        "raw nucleotide records",
        len(m),
        "unique pv",
        m.AA_Change.nunique(),
        flush=True,
    )
    docs = {}
    ids = list(m.vid)
    for start in range(0, len(ids), 200):
        chunk = ids[start : start + 200]
        ok = False
        for attempt in range(3):
            try:
                r = requests.post(
                    f"{API}/query", json={"q": chunk, "fields": FIELDS, "size": 5}, timeout=90
                )
                if r.status_code == 200:
                    js = r.json()
                    got = 0
                    if isinstance(js, list):
                        for h in js:
                            if isinstance(h, dict) and h.get("_id"):
                                docs[h["_id"]] = h
                                got += 1
                    print("chunk", start, "returned", got, "docs; total", len(docs), flush=True)
                    ok = True
                    break
                print("chunk status", r.status_code, r.text[:100], flush=True)
            except Exception as e:
                print("chunk error", type(e).__name__, str(e)[:120], flush=True)
            time.sleep(3)
        if not ok:
            raise SystemExit(f"ERROR: MyVariant batch query failed for chunk starting {start}")
    rows = []
    for i, row in m.iterrows():
        h = docs.get(row.vid, {})
        db = h.get("dbnsfp", {}) if isinstance(h, dict) else {}
        rows.append(
            dict(
                record_index=int(i),
                vid=row.vid,
                _id=h.get("_id", ""),
                rsid=(h.get("dbsnp", {}) or {}).get("rsid", ""),
                REVEL=scalar(
                    (db.get("revel") or {}).get("score")
                    if isinstance(db.get("revel"), dict)
                    else None
                ),
                BayesDel=scalar(
                    ((db.get("bayesdel") or {}).get("add_af") or {}).get("score")
                    if isinstance(db.get("bayesdel"), dict)
                    else None
                ),
                ClinPred=scalar(
                    (db.get("clinpred") or {}).get("score")
                    if isinstance(db.get("clinpred"), dict)
                    else None
                ),
                EVE=scalar(
                    (db.get("eve") or {}).get("score") if isinstance(db.get("eve"), dict) else None
                ),
                AlphaMissense_dbNSFP=scalar(
                    (db.get("alphamissense") or {}).get("score")
                    if isinstance(db.get("alphamissense"), dict)
                    else None
                ),
                protein_variant_1letter=row.protein_variant,
                AA_Change=row.AA_Change,
                func_class=row["func.class"],
                position_hg19=int(row["position (hg19)"]),
                reference=row["reference"],
                alt=row["alt"],
            )
        )
    r = pd.DataFrame(rows)
    dest = output_path(cfg, "enhance_005/sge_primary_record_scores.csv")
    r.to_csv(dest, index=False)
    agg = (
        r.groupby("AA_Change")
        .agg(
            n_records=("vid", "size"),
            REVEL=("REVEL", "mean"),
            BayesDel=("BayesDel", "mean"),
            ClinPred=("ClinPred", "mean"),
            EVE=("EVE", "mean"),
            AlphaMissense_dbNSFP=("AlphaMissense_dbNSFP", "mean"),
        )
        .reset_index()
    )
    dest2 = output_path(cfg, "enhance_005/sge_primary_comparator_scores_by_protein.csv")
    agg.to_csv(dest2, index=False)
    print(
        "SGE records",
        len(r),
        "missing:",
        {k: int(r[k].isna().sum()) for k in ["REVEL", "BayesDel", "ClinPred", "EVE"]},
        "protein coverage:",
        {k: int(agg[k].notna().sum()) for k in ["REVEL", "BayesDel", "ClinPred", "EVE"]},
        "->",
        dest2,
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    add_config_argument(ap)
    ap.add_argument("--dataset", choices=["all", "brca630", "sge"], default="all")
    args = ap.parse_args()
    cfg = load_config(args.config)
    if args.dataset in ("all", "brca630"):
        fetch_brca(cfg)
    if args.dataset in ("all", "sge"):
        fetch_sge(cfg)


if __name__ == "__main__":
    main()
