#!/usr/bin/env python3
"""PARP-ENHANCE-004 C3: subgroups using seed-mean OOF six-feature probabilities."""
import pandas as pd, numpy as np, re
from sklearn.metrics import roc_auc_score
from pathlib import Path
ROOT=Path('/Users/taozhu/jcode/PARPiresist_StructBiomarker'); OUT=ROOT/'results/enhance_004'
m=pd.read_csv(OUT/'oof_seed_mean_predictions.csv')
d=pd.read_csv(ROOT/'data/processed/dedup_v1/features_brca_dedup_v1.csv')
# bring FoldX status from foldx_fair_merged (167)
fx=pd.read_csv(ROOT/'results/foldx_fair_merged.csv')
fx['AA_Change']=fx['Gene']+'|'+fx['Position'].astype(str)+'|'+fx['ref1'].astype(str)+'|'+fx['alt1'].astype(str)
# build same key from dedup d using AA_Change one-letter
AA3TO1={'Ala':'A','Arg':'R','Asn':'N','Asp':'D','Cys':'C','Gln':'Q','Glu':'E','Gly':'G','His':'H','Ile':'I','Leu':'L','Lys':'K','Met':'M','Phe':'F','Pro':'P','Ser':'S','Thr':'T','Trp':'W','Tyr':'Y','Val':'V'}
def split(aa):
    mm=re.match(r'^p\.([A-Za-z]{3})(\d+)([A-Za-z]{3})$',str(aa))
    return mm.groups() if mm else (None,None,None)
keys=[]
for r in d.itertuples():
    a,pos,b=split(r.AA_Change)
    keys.append(f'{r.Gene}|{r.Position}|{AA3TO1.get(a,"?")}|{AA3TO1.get(b,"?")}')
d['fx_key']=keys
d['foldx_computable']=d['fx_key'].isin(set(fx['AA_Change'])).astype(int)
print('foldx computable in 630:',d.foldx_computable.sum(),'classes',d[d.foldx_computable==1].Label.value_counts().to_dict())
m=m.merge(d[['Gene','Position','AA_Change','foldx_computable']],on=['Gene','Position','AA_Change'],how='left')
assert m.foldx_computable.notna().all(); m['foldx_computable']=m.foldx_computable.astype(int)
print('merged n',len(m),'fx',int(m.foldx_computable.sum()))
rng=np.random.default_rng(20261220)
def boot_auc(y,p,nboot=2000):
    vals=[]; n=len(y); y=np.asarray(y); p=np.asarray(p)
    for _ in range(nboot):
        idx=rng.integers(0,n,n); yy=y[idx]
        if len(np.unique(yy))<2: continue
        vals.append(roc_auc_score(yy,p[idx]))
    return np.percentile(vals,[2.5,97.5]) if vals else (np.nan,np.nan)
def rowstats(x,name,gmp=None):
    y=x.Label.values.astype(int); p=x.seed_mean_prob.values.astype(float); pred=(p>0.5).astype(int)
    TP=int(((pred==1)&(y==1)).sum()); FN=int(((pred==0)&(y==1)).sum()); TN=int(((pred==0)&(y==0)).sum()); FP=int(((pred==1)&(y==0)).sum())
    out=dict(group=name,n=len(x),n_pathogenic=int((y==1).sum()),n_benign=int((y==0).sum()))
    if len(np.unique(y))==2:
        out['auc']=roc_auc_score(y,p); lo,hi=boot_auc(y,p); out['auc_lo']=lo; out['auc_hi']=hi
        out['sensitivity']=TP/(TP+FN); out['specificity']=TN/(TN+FP)
    else: out['auc']=np.nan; out['auc_lo']=np.nan; out['auc_hi']=np.nan; out['sensitivity']=np.nan; out['specificity']=np.nan
    return out
# gene
rows=[]
for g in ['BRCA1','BRCA2']:
    rows.append(rowstats(m[m.Gene==g],g))
gene=pd.DataFrame(rows); gene.to_csv(OUT/'subgroup_gene.csv',index=False); print('\nBy gene:'); print(gene.round(4).to_string(index=False))
# domain
rows=[]
for g,x in m.groupby('Domain'):
    y=x.Label.values.astype(int)
    eligible=(len(x)>=30 and (y==0).sum()>=10 and (y==1).sum()>=10)
    r=rowstats(x,g) if eligible else dict(group=g,n=len(x),n_pathogenic=int((y==1).sum()),n_benign=int((y==0).sum()),auc=np.nan,auc_lo=np.nan,auc_hi=np.nan,sensitivity=np.nan,specificity=np.nan)
    r['auc_reported']=bool(eligible); rows.append(r)
dom=pd.DataFrame(rows); dom=dom.sort_values('n',ascending=False); dom.to_csv(OUT/'subgroup_domain.csv',index=False); print('\nBy domain:'); print(dom.round(4).to_string(index=False))
# FoldX availability
fxg=pd.DataFrame([rowstats(m[m.foldx_computable==1],'FoldX computable'),rowstats(m[m.foldx_computable==0],'FoldX not computable')]); fxg.to_csv(OUT/'subgroup_foldx_availability.csv',index=False); print('\nBy FoldX availability:'); print(fxg.round(4).to_string(index=False))
# AUC difference bootstrap (independent within-subset resampling)
a=m[m.foldx_computable==1]; b=m[m.foldx_computable==0]; diffs=[]
for _ in range(2000):
    ia=rng.integers(0,len(a),len(a)); ib=rng.integers(0,len(b),len(b))
    ya=a.Label.values[ia]; yb=b.Label.values[ib]
    if len(np.unique(ya))<2 or len(np.unique(yb))<2: continue
    diffs.append(roc_auc_score(ya,a.seed_mean_prob.values[ia])-roc_auc_score(yb,b.seed_mean_prob.values[ib]))
diffs=np.array(diffs); diffrows=pd.DataFrame([dict(comparison='FoldX computable minus not computable',auc_diff=float(np.mean(diffs)),ci_low=float(np.percentile(diffs,2.5)),ci_high=float(np.percentile(diffs,97.5)),n_boot_valid=len(diffs))]); diffrows.to_csv(OUT/'subgroup_auc_differences.csv',index=False); print('\nAUC difference:'); print(diffrows.round(4).to_string(index=False))
