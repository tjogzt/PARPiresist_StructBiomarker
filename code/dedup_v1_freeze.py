#!/usr/bin/env python3
"""
Dedup v1 freeze: unique protein variants = Gene + AA_Change (normalized string).

Inputs (read-only):
  data/processed/features_scored.csv             (644 rows, BRCA1/2)
  data/processed/features_pangene_v2.csv         (986 rows, BRCA + 8 non-BRCA genes)
  data/processed/clinvar_missense_highconf.csv   (ClinVar_ID for BRCA)
  data/processed/clinvar_<GENE>_highconf.csv     (AlleleID for non-BRCA; row order aligns with features_pangene_v2)

Rules:
  - dedupe key: (Gene, AA_Change.strip())
  - keep the record with the highest Review_score;
  - ties: smallest numeric ClinVar ID; then smallest original row index.
  - Label conflicts are counted and must be 0.
Outputs under data/processed/dedup_v1/:
  features_brca_dedup_v1.csv, features_pangene_dedup_v1.csv
  clinvar_id_map_brca_v1.csv, clinvar_id_map_pangene_v1.csv
  frozen_manifest_v1.json
"""
import pandas as pd, numpy as np, json, hashlib, os
from pathlib import Path
from datetime import datetime

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'data/processed/dedup_v1'
OUT.mkdir(parents=True, exist_ok=True)

def sha(p):
    h=hashlib.sha256(); h.update(Path(p).read_bytes()); return h.hexdigest()

sc = pd.read_csv(ROOT/'data/processed/features_scored.csv')
pg = pd.read_csv(ROOT/'data/processed/features_pangene_v2.csv')

# --- attach per-row ClinVar ID to pan-gene by positional alignment with per-gene files ---
pg = pg.reset_index(drop=True)
clin_ids = [None]*len(pg)
src_files = {}
for g in ['BRCA1','BRCA2']:
    src = pd.read_csv(ROOT/'data/processed/clinvar_missense_highconf.csv')
    src = src[src.Gene==g].reset_index(drop=True)
    sub = pg[pg.Gene==g]
    assert len(sub)==len(src)
    assert (sub['AA_Change'].values==src['AA_Change'].values).all(), g
    for i, idx in enumerate(sub.index):
        clin_ids[idx] = str(src.loc[i,'ClinVar_ID'])
    src_files[g]='data/processed/clinvar_missense_highconf.csv'
for g in ['ATM','BARD1','BRIP1','CHEK2','PALB2','RAD51C','RAD51D','RAD51']:
    src = pd.read_csv(ROOT/f'data/processed/clinvar_{g}_highconf.csv').reset_index(drop=True)
    sub = pg[pg.Gene==g]
    assert len(sub)==len(src)
    assert (sub['AA_Change'].values==src['AA_Change'].values).all(), g
    for i, idx in enumerate(sub.index):
        clin_ids[idx] = str(src.loc[i,'AlleleID'])
    src_files[g]=f'data/processed/clinvar_{g}_highconf.csv'
pg['ClinVar_ID'] = clin_ids
pg['AA_Change'] = pg['AA_Change'].astype(str).str.strip()
sc['AA_Change'] = sc['AA_Change'].astype(str).str.strip()
sc['ClinVar_ID'] = sc['ClinVar_ID'].astype(str)

FEATURES = ['BLOSUM62','Grantham','Combined_score','Domain_importance','In_functional_domain','Is_PPI_interface']

def cid_num(x):
    try: return int(x)
    except: return 10**18

def dedup(df, name):
    rows=[]; maps=[]
    for (gene, aa), sub in df.groupby(['Gene','AA_Change'], sort=False):
        sub = sub.copy()
        sub['_cidnum'] = sub['ClinVar_ID'].map(cid_num)
        sub = sub.sort_values(['Review_score','_cidnum'], ascending=[False, True], kind='stable')
        keep = sub.iloc[0]
        n = len(sub)
        ids_all = ';'.join(sorted(set(sub['ClinVar_ID'].astype(str)), key=cid_num))
        rs_all = ';'.join(str(int(v)) for v in sub['Review_score'])
        label_conflict = int(sub['Label'].nunique()>1)
        review_conflict = int(sub['Review_score'].nunique()>1)
        # feature consistency check
        feat_conflicts = []
        for c in FEATURES + ['Domain','Is_PPI_interface']:
            if c in sub.columns and sub[c].nunique(dropna=False)>1:
                feat_conflicts.append(c)
        keepd = keep.drop(labels=['_cidnum']).to_dict()
        rows.append(keepd)
        maps.append({'Gene':gene,'AA_Change':aa,'n_records':n,
                     'kept_ClinVar_ID':keep['ClinVar_ID'],
                     'merged_ClinVar_IDs':ids_all,
                     'all_Review_scores':rs_all,
                     'final_Review_score':int(keep['Review_score']),
                     'Label':int(keep['Label']),
                     'label_conflict':label_conflict,'review_conflict':review_conflict,
                     'feature_conflict':';'.join(feat_conflicts) if feat_conflicts else ''})
    out = pd.DataFrame(rows)
    mp = pd.DataFrame(maps)
    print(f'[{name}] {len(df)} -> {len(out)} unique | label conflicts {mp.label_conflict.sum()} | review conflicts {mp.review_conflict.sum()} | feature conflicts {(mp.feature_conflict!="").sum()}')
    return out, mp

brca, map_b = dedup(sc, 'brca')
pang, map_p = dedup(pg, 'pangene')
brca.to_csv(OUT/'features_brca_dedup_v1.csv', index=False)
pang.to_csv(OUT/'features_pangene_dedup_v1.csv', index=False)
map_b.to_csv(OUT/'clinvar_id_map_brca_v1.csv', index=False)
map_p.to_csv(OUT/'clinvar_id_map_pangene_v1.csv', index=False)

manifest = {
 'created': datetime.now().isoformat(timespec='seconds'),
 'rule': 'unique protein variant = Gene + AA_Change; keep highest Review_score; tie-break smallest numeric ClinVar ID then original row index',
 'input_sha256': {
   'features_scored.csv': sha(ROOT/'data/processed/features_scored.csv'),
   'features_pangene_v2.csv': sha(ROOT/'data/processed/features_pangene_v2.csv'),
 },
 'output_sha256': {
   'features_brca_dedup_v1.csv': sha(OUT/'features_brca_dedup_v1.csv'),
   'features_pangene_dedup_v1.csv': sha(OUT/'features_pangene_dedup_v1.csv'),
   'clinvar_id_map_brca_v1.csv': sha(OUT/'clinvar_id_map_brca_v1.csv'),
   'clinvar_id_map_pangene_v1.csv': sha(OUT/'clinvar_id_map_pangene_v1.csv'),
 },
 'counts': {'brca_input':len(sc),'brca_unique':len(brca),'pangene_input':len(pg),'pangene_unique':len(pang)},
}
(OUT/'frozen_manifest_v1.json').write_text(json.dumps(manifest, ensure_ascii=False, indent=2))
print('manifest written')
