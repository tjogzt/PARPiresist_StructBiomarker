#!/usr/bin/env python3
"""PARP-ENHANCE-004 C1a: build Findlay 2018 BRCA1 SGE protein-variant feature table.

Input: data/external/findlay_2018/41586_2018_461_MOESM3_ESM.xlsx (Supplemental Table 3)
Rules (pre-specified in PARP_ENHANCE_004_ANALYSIS_PLAN.md + addendum):
- missense rows with a protein_variant only
- collapse nucleotide-level records to unique protein variant (Gene+AA_Change)
- primary uses source func.class only if all records agree; discordant proteins flagged
- sensitivity class by mean function.score.mean using source boundaries
- six features computed with frozen definitions in code/domain_annotation.py + BLOSUM62/Grantham.
"""
import pandas as pd, numpy as np, re, importlib.util, hashlib
from pathlib import Path
ROOT=Path('/Users/taozhu/jcode/PARPiresist_StructBiomarker')
OUT=ROOT/'results/enhance_004'; OUT.mkdir(parents=True,exist_ok=True)
# import domain_annotation
spec=importlib.util.spec_from_file_location('domain_annotation', ROOT/'code/domain_annotation.py')
da=importlib.util.module_from_spec(spec); spec.loader.exec_module(da)

# BLOSUM62/Grantham matrices from code/blosum_grantham_score.py (import module would execute its main block; parse via exec only up to BASE line)
src=(ROOT/'code/blosum_grantham_score.py').read_text()
# execute the module until the BASE line to obtain dicts only
head=src.split("BASE =")[0]
ns={}; exec(head, ns)
BLOSUM62=ns['BLOSUM62']; GRANTHAM=ns['GRANTHAM']; AA_3TO1=ns['AA_3TO1']
AA1TO3={v:k for k,v in AA_3TO1.items()}

inp=ROOT/'data/external/findlay_2018/41586_2018_461_MOESM3_ESM.xlsx'
d=pd.read_excel(inp,header=2)
m=d[(d['consequence'].astype(str).str.strip()=='Missense') & d['protein_variant'].notna()].copy()
def conv(pv):
    mm=re.match(r'^p\.([A-Z])(\d+)([A-Z])$',str(pv).strip())
    if not mm: return None
    a,pos,b=mm.groups()
    if a not in AA1TO3 or b not in AA1TO3: return None
    return f'p.{AA1TO3[a]}{pos}{AA1TO3[b]}'
m['AA_Change']=m['protein_variant'].map(conv)
m=m[m.AA_Change.notna()].copy()
m['ref1']=m['protein_variant'].str[2]; m['alt1']=m['protein_variant'].str[-1]; m['Position']=m['aa_pos'].astype(int)
g=m.groupby('AA_Change')
agg=g.agg(protein_variant_1letter=('protein_variant','first'), Position=('Position','first'),
          ref1=('ref1','first'), alt1=('alt1','first'),
          n_records=('func.class','size'), n_classes=('func.class','nunique'),
          func_class_mode=('func.class',lambda s: s.value_counts().idxmax()),
          func_score_mean=('function.score.mean','mean'))
agg['func_class_source']=np.where(agg.n_classes==1, agg.func_class_mode, 'DISCORDANT')
agg['func_class_resolved']=np.where(agg.func_score_mean>-0.7484,'FUNC',np.where(agg.func_score_mean<-1.3283,'LOF','INT'))
agg=agg.reset_index()
# features
rows=[]
for r in agg.itertuples():
    ref=r.ref1; alt=r.alt1
    bl=BLOSUM62.get((ref,alt),np.nan); gr=GRANTHAM.get((ref,alt),np.nan)
    dom,imp=da.get_domain('BRCA1',int(r.Position))
    inf=da.is_functional_domain('BRCA1',int(r.Position))
    ppi,_=da.is_ppi_interface('BRCA1',int(r.Position))
    rows.append(dict(r._asdict()) | {'Gene':'BRCA1','BLOSUM62':bl,'Grantham':gr,'Combined_score':-bl+gr/200.0,
        'Domain':dom,'Domain_importance':imp,'In_functional_domain':inf,'Is_PPI_interface':ppi})
out=pd.DataFrame(rows)
b=pd.read_csv(ROOT/'data/processed/dedup_v1/features_brca_dedup_v1.csv')
bset=set(b['AA_Change'])
out['in_630']=out['AA_Change'].isin(bset)
# order columns
cols=['Gene','protein_variant_1letter','AA_Change','Position','ref1','alt1','n_records','n_classes','func_class_source','func_class_resolved','func_score_mean','BLOSUM62','Grantham','Combined_score','Domain','Domain_importance','In_functional_domain','Is_PPI_interface','in_630']
out=out[cols].sort_values(['Position','AA_Change'])
out.to_csv(OUT/'sge_variants_features.csv',index=False)
print('input sha256',hashlib.sha256(inp.read_bytes()).hexdigest())
print('missense rows',len(m),'unique protein variants',len(out))
print('source class',out['func_class_source'].value_counts().to_dict())
print('resolved class',out['func_class_resolved'].value_counts().to_dict())
print('in630',int(out.in_630.sum()),'| non-overlap',int((~out.in_630).sum()))
print('non-overlap binary (FUNC/LOF, source non-discordant):')
x=out[(~out.in_630)&(out.func_class_source.isin(['FUNC','LOF']))]
print(x['func_class_source'].value_counts().to_dict(), 'n=',len(x))
print('missing features',out[['BLOSUM62','Grantham','Combined_score','Domain_importance','In_functional_domain','Is_PPI_interface']].isna().sum().to_dict())
