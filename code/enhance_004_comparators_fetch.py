#!/usr/bin/env python3
"""PARP-ENHANCE-004 C4: fetch REVEL, BayesDel(add_af), ClinPred from MyVariant.info (dbNSFP) for the 630 dedup variants."""
import pandas as pd, numpy as np, requests, json, time, re
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
ROOT=Path('/Users/taozhu/jcode/PARPiresist_StructBiomarker'); OUT=ROOT/'results/enhance_004'; OUT.mkdir(exist_ok=True,parents=True)
c=pd.read_csv(ROOT/'data/processed/clinvar_missense_highconf.csv')
b=pd.read_csv(ROOT/'data/processed/dedup_v1/features_brca_dedup_v1.csv')
c=c[c.ClinVar_ID.astype(str).isin(b.ClinVar_ID.astype(str))].copy()
print('n variants',len(c),'SNV',sum((c.Ref.str.len()==1)&(c.Alt.str.len()==1)))
c['rs']='rs'+c.RS_ID.astype(str)
fields='dbsnp.rsid,dbnsfp.revel,dbnsfp.bayesdel,dbnsfp.clinpred,dbnsfp.eve,dbnsfp.alphamissense'
def fetch(row):
    rs=row.rs; ref=str(row.Ref); alt=str(row.Alt)
    out={'Gene':row.Gene,'AA_Change':row.AA_Change,'ClinVar_ID':str(row.ClinVar_ID),'RS_ID':str(row.RS_ID),'Ref':ref,'Alt':alt,'Label':int(str(row.Label).strip().lower() in ['pathogenic','likely pathogenic','pathogenic/likely pathogenic']),'query_rs':rs}
    try:
        r=requests.get(f'https://myvariant.info/v1/variant/{rs}',params={'assembly':'hg19','fields':fields},timeout=25)
        if r.status_code!=200: out['error']=f'HTTP {r.status_code}'; return out
        js=r.json(); hits=js if isinstance(js,list) else [js]
        # choose hit matching ref>alt in _id (exact allele), fallback first hit with dbnsfp
        match=None
        for h in hits:
            hid=str(h.get('_id',''))
            if hid.endswith(f'{ref}>{alt}'): match=h; break
        out['n_hits']=len(hits); out['n_dbnsfp_hits']=sum(1 for h in hits if h.get('dbnsfp'))
        out['matched_allele']=match is not None
        h=match if match is not None else (next((x for x in hits if x.get('dbnsfp')),None))
        if h is None: return out
        out['_id']=h.get('_id'); db=h.get('dbnsfp',{})
        def scalar(x):
            if x is None: return None
            if isinstance(x,list): 
                vals=[v for v in x if isinstance(v,(int,float)) and not pd.isna(v)]
                return float(np.max(vals)) if vals else None
            try: return float(x)
            except: return None
        out['REVEL']=scalar(db.get('revel',{}).get('score') if isinstance(db.get('revel'),dict) else None)
        bd=db.get('bayesdel',{})
        out['BayesDel']=scalar(bd.get('add_af',{}).get('score') if isinstance(bd,dict) else None)
        cp=db.get('clinpred',{})
        out['ClinPred']=scalar(cp.get('score') if isinstance(cp,dict) else None)
        out['EVE']=scalar(db.get('eve',{}).get('score') if isinstance(db.get('eve'),dict) else None)
        return out
    except Exception as e:
        out['error']=f'{type(e).__name__}:{str(e)[:100]}'; return out
rows=[]
with ThreadPoolExecutor(max_workers=6) as ex:
    futs=[ex.submit(fetch,row) for row in c.itertuples(index=False)]
    for i,f in enumerate(as_completed(futs)):
        rows.append(f.result())
    print('done',len(rows))
df=pd.DataFrame(rows).sort_values(['Gene','AA_Change'])
df.to_csv(OUT/'comparator_scores_raw.csv',index=False)
print('coverage: REVEL',df.REVEL.notna().sum(),'BayesDel',df.BayesDel.notna().sum(),'ClinPred',df.ClinPred.notna().sum(),'EVE',df.EVE.notna().sum())
print('errors',df.error.notna().sum(),df.error.value_counts().head().to_dict())
print('matched allele',df.matched_allele.sum() if 'matched_allele' in df else 'NA')
print(df[['Gene','AA_Change','REVEL','BayesDel','ClinPred','EVE']].head())
