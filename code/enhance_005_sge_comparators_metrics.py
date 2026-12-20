#!/usr/bin/env python3
"""PARP-ENHANCE-005 item 1: SGE comparator AUCs (AlphaMissense, REVEL, BayesDel, ClinPred)."""
import pandas as pd, numpy as np
from sklearn.metrics import roc_auc_score
from pathlib import Path
ROOT=Path('/Users/taozhu/jcode/PARPiresist_StructBiomarker'); OUT=ROOT/'results/enhance_005'
sge=pd.read_csv(ROOT/'results/enhance_004/sge_predictions.csv')
prim=sge[(~sge.in_630)&(sge.func_class_source.isin(['FUNC','LOF']))].copy(); prim['y']=(prim.func_class_source=='LOF').astype(int)
comp=pd.read_csv(OUT/'sge_primary_comparator_scores_by_protein.csv')
prim=prim.merge(comp[['AA_Change','REVEL','BayesDel','ClinPred','EVE']],on='AA_Change',how='left')
# AlphaMissense official local file, BRCA1 P38398
am=pd.read_csv(ROOT/'data/processed/AlphaMissense_BRCA1_BRCA2.tsv.gz',sep='\t',comment='#',header=None,names=['chr','pos','ref','alt','assembly','uniprot','transcript','protein_variant','am_score','am_class'],dtype={'protein_variant':str})
am=am[am.uniprot=='P38398'].drop_duplicates('protein_variant')[['protein_variant','am_score','am_class']]
prim['protein_variant']=prim['protein_variant_1letter'].str[2:]
prim=prim.merge(am,on='protein_variant',how='left')
print('primary n',len(prim),'AM matched',prim.am_score.notna().sum(),'REVEL',prim.REVEL.notna().sum(),'BayesDel',prim.BayesDel.notna().sum(),'ClinPred',prim.ClinPred.notna().sum(),'EVE',prim.EVE.notna().sum())
rng=np.random.default_rng(20261220)
def boot_auc(y,s,nboot=2000):
    vals=[]; n=len(y); y=np.asarray(y); s=np.asarray(s)
    for _ in range(nboot):
        idx=rng.integers(0,n,n); yy=y[idx]
        if len(np.unique(yy))<2: continue
        vals.append(roc_auc_score(yy,s[idx]))
    return np.percentile(vals,[2.5,97.5])
rows=[]; diffs=[]
for name,col in [('AlphaMissense','am_score'),('REVEL','REVEL'),('BayesDel','BayesDel'),('ClinPred','ClinPred')]:
    x=prim[prim[col].notna()].copy(); y=x.y.values; s=x[col].values; p=x.pred_prob.values
    assert len(np.unique(y))==2
    auc=roc_auc_score(y,s); lo,hi=boot_auc(y,s); auc_m=roc_auc_score(y,p); ml,mh=boot_auc(y,p)
    vals=[]
    for _ in range(2000):
        idx=rng.integers(0,len(x),len(x)); yy=y[idx]
        if len(np.unique(yy))<2: continue
        vals.append(roc_auc_score(yy,p[idx])-roc_auc_score(yy,s[idx]))
    vals=np.array(vals)
    rows.append(dict(comparator=name,n_matched=len(x),n_FUNC=int((y==0).sum()),n_LOF=int((y==1).sum()),coverage_pct=round(100*len(x)/len(prim),1),AUC_comparator=auc,AUC_comparator_lo=lo,AUC_comparator_hi=hi,AUC_six_feature_same_set=auc_m,AUC_six_feature_lo=ml,AUC_six_feature_hi=mh))
    diffs.append(dict(comparator=name,n_matched=len(x),AUC_comparator=auc,AUC_six_feature=auc_m,delta_AUC_model_minus_comparator=float(vals.mean()),delta_CI_low=float(np.percentile(vals,2.5)),delta_CI_high=float(np.percentile(vals,97.5))))
auc=pd.DataFrame(rows); dd=pd.DataFrame(diffs)
auc.to_csv(OUT/'sge_comparator_auc.csv',index=False); dd.to_csv(OUT/'sge_comparator_paired_differences.csv',index=False)
print(auc.round(4).to_string(index=False)); print('\nPaired differences:'); print(dd.round(4).to_string(index=False))
# EVE explicit
pd.DataFrame([dict(comparator='EVE',n_matched=0,coverage_pct=0.0,note='not available from MyVariant.info/dbNSFP fields; no approximation')]).to_csv(OUT/'sge_comparator_EVE_missing.csv',index=False)
