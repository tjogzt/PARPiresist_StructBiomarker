#!/usr/bin/env python3
"""PARP-ENHANCE-005 item 1: fetch REVEL/BayesDel(add_af)/ClinPred for primary SGE variants (n=1,508) using batched MyVariant.info queries by hg19 variant ID."""
import pandas as pd, numpy as np, requests, re, json
from pathlib import Path
ROOT=Path('/Users/taozhu/jcode/PARPiresist_StructBiomarker'); OUT=ROOT/'results/enhance_005'; OUT.mkdir(parents=True,exist_ok=True)
AA1TO3={'A':'Ala','R':'Arg','N':'Asn','D':'Asp','C':'Cys','Q':'Gln','E':'Glu','G':'Gly','H':'His','I':'Ile','L':'Leu','K':'Lys','M':'Met','F':'Phe','P':'Pro','S':'Ser','T':'Thr','W':'Trp','Y':'Tyr','V':'Val'}
d=pd.read_excel(ROOT/'data/external/findlay_2018/41586_2018_461_MOESM3_ESM.xlsx',header=2)
m=d[(d['consequence'].astype(str).str.strip()=='Missense') & d['protein_variant'].notna()].copy().reset_index(drop=True)
def conv(pv):
    mm=re.match(r'^p\.([A-Z])(\d+)([A-Z])$',str(pv)); a,pos,b=mm.groups(); return f'p.{AA1TO3[a]}{pos}{AA1TO3[b]}'
m['AA_Change']=m.protein_variant.map(conv)
sge=pd.read_csv(ROOT/'results/enhance_004/sge_predictions.csv')
prim=sge[(~sge.in_630)&(sge.func_class_source.isin(['FUNC','LOF']))].copy()
pset=set(prim.AA_Change)
m=m[m.AA_Change.isin(pset)].copy().reset_index(drop=True)
m['vid']='chr'+m['chromosome'].astype(str)+':g.'+m['position (hg19)'].astype(int).astype(str)+m['reference'].astype(str)+'>'+m['alt'].astype(str)
print('primary protein variants',len(prim),'raw nucleotide records',len(m),'unique pv',m.AA_Change.nunique(), flush=True)
fields='dbsnp.rsid,dbnsfp.revel,dbnsfp.bayesdel,dbnsfp.clinpred,dbnsfp.eve,dbnsfp.alphamissense'
def sc(x):
    if x is None: return np.nan
    if isinstance(x,list):
        vals=[v for v in x if isinstance(v,(int,float))]; return float(np.max(vals)) if vals else np.nan
    try: return float(x)
    except: return np.nan
docs={}
ids=list(m.vid)
for start in range(0,len(ids),200):
    chunk=ids[start:start+200]
    for attempt in range(3):
        try:
            r=requests.post('https://myvariant.info/v1/query',json={'q':chunk,'fields':fields,'size':5},timeout=90)
            if r.status_code==200:
                js=r.json(); got=0
                if isinstance(js,list):
                    for h in js:
                        if isinstance(h,dict) and h.get('_id'): docs[h['_id']]=h; got+=1
                print('chunk',start,'..',start+len(chunk),'returned',got,'docs; total docs',len(docs), flush=True)
                break
            else: print('chunk status',r.status_code,r.text[:100], flush=True)
        except Exception as e: print('chunk error',type(e).__name__,str(e)[:120], flush=True)
        import time; time.sleep(3)
rows=[]
for i,row in m.iterrows():
    h=docs.get(row.vid,{}); db=h.get('dbnsfp',{}) if isinstance(h,dict) else {}
    rows.append(dict(record_index=int(i),vid=row.vid,_id=h.get('_id',''),rsid=(h.get('dbsnp',{}) or {}).get('rsid',''),
        REVEL=sc((db.get('revel') or {}).get('score') if isinstance(db.get('revel'),dict) else None),
        BayesDel=sc(((db.get('bayesdel') or {}).get('add_af') or {}).get('score') if isinstance(db.get('bayesdel'),dict) else None),
        ClinPred=sc((db.get('clinpred') or {}).get('score') if isinstance(db.get('clinpred'),dict) else None),
        EVE=sc((db.get('eve') or {}).get('score') if isinstance(db.get('eve'),dict) else None),
        AlphaMissense_dbNSFP=sc((db.get('alphamissense') or {}).get('score') if isinstance(db.get('alphamissense'),dict) else None),
        protein_variant_1letter=row.protein_variant,AA_Change=row.AA_Change,func_class=row._6 if False else row['func.class'],position_hg19=int(row['position (hg19)']),reference=row['reference'],alt=row['alt']))
r=pd.DataFrame(rows); r.to_csv(OUT/'sge_primary_record_scores.csv',index=False)
agg=r.groupby('AA_Change').agg(n_records=('vid','size'),REVEL=('REVEL','mean'),BayesDel=('BayesDel','mean'),ClinPred=('ClinPred','mean'),EVE=('EVE','mean'),AlphaMissense_dbNSFP=('AlphaMissense_dbNSFP','mean')).reset_index()
agg.to_csv(OUT/'sge_primary_comparator_scores_by_protein.csv',index=False)
print('records',len(r),'missing:',{k:int(r[k].isna().sum()) for k in ['REVEL','BayesDel','ClinPred','EVE']}, flush=True)
print('protein-level coverage of',len(prim),':',{k:int(agg[k].notna().sum()) for k in ['REVEL','BayesDel','ClinPred','EVE']}, flush=True)
