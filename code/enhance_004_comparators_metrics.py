#!/usr/bin/env python3
"""PARP-ENHANCE-004 C4: comparator coverage, matched-subset AUC, paired bootstrap AUC differences."""
import pandas as pd, numpy as np
from sklearn.metrics import roc_auc_score
from pathlib import Path
ROOT=Path('/Users/taozhu/jcode/PARPiresist_StructBiomarker'); OUT=ROOT/'results/enhance_004'
c=pd.read_csv(OUT/'comparator_scores_raw.csv'); o=pd.read_csv(OUT/'oof_seed_mean_predictions.csv')
m=c.merge(o[['Gene','AA_Change','seed_mean_prob','Label']],on=['Gene','AA_Change'],how='inner',suffixes=('_c',''))
print('merged',len(m),'labels agree',(m.Label_c==m.Label).all())
comps=['REVEL','BayesDel','ClinPred','EVE']
cov=[]
for k in comps:
    n=m[k].notna().sum(); cov.append(dict(comparator=k,n_total=len(m),n_scored=int(n),coverage_pct=round(100*n/len(m),1)))
cov=pd.DataFrame(cov); cov.to_csv(OUT/'comparator_coverage.csv',index=False); print(cov.to_string(index=False))
# also raw coverage before merge
raw=c.copy(); 
rng=np.random.default_rng(20261220)
def boot_auc(y,s,nboot=2000):
    vals=[]; n=len(y); y=np.asarray(y); s=np.asarray(s)
    for _ in range(nboot):
        idx=rng.integers(0,n,n); yy=y[idx]
        if len(np.unique(yy))<2: continue
        vals.append(roc_auc_score(yy,s[idx]))
    return np.percentile(vals,[2.5,97.5]) if vals else (np.nan,np.nan)
auc_rows=[]; diff_rows=[]
for k in ['REVEL','BayesDel','ClinPred']:  # EVE all missing
    x=m[m[k].notna()].copy(); y=x.Label.values.astype(int)
    auc_comp=roc_auc_score(y,x[k]); lo,hi=boot_auc(y,x[k].values)
    auc_model=roc_auc_score(y,x.seed_mean_prob); ml,mh=boot_auc(y,x.seed_mean_prob.values)
    auc_rows.append(dict(comparator=k,n=len(x),n_pathogenic=int((y==1).sum()),n_benign=int((y==0).sum()),AUC=auc_comp,AUC_lo=lo,AUC_hi=hi))
    auc_rows.append(dict(comparator='Six-feature model (same matched set)',n=len(x),n_pathogenic=int((y==1).sum()),n_benign=int((y==0).sum()),AUC=auc_model,AUC_lo=ml,AUC_hi=mh))
    # paired bootstrap difference model - comparator
    vals=[]
    for _ in range(2000):
        idx=rng.integers(0,len(x),len(x)); yy=y[idx]
        if len(np.unique(yy))<2: continue
        vals.append(roc_auc_score(yy,x.seed_mean_prob.values[idx])-roc_auc_score(yy,x[k].values[idx]))
    vals=np.array(vals)
    diff_rows.append(dict(comparator=k,n=len(x),auc_six_feature=auc_model,auc_comparator=auc_comp,delta_auc_model_minus_comparator=float(np.mean(vals)),ci_low=float(np.percentile(vals,2.5)),ci_high=float(np.percentile(vals,97.5)),prob_model_better=float((vals>0).mean()),n_boot_valid=len(vals)))
auc=pd.DataFrame(auc_rows); auc.to_csv(OUT/'comparator_auc.csv',index=False)
diff=pd.DataFrame(diff_rows); diff.to_csv(OUT/'comparator_paired_differences.csv',index=False)
print('\nAUC:'); print(auc.round(4).to_string(index=False))
print('\nPaired differences:'); print(diff.round(4).to_string(index=False))
# EVE reason evidence
print('\nEVE non-null in raw:',int(c['EVE'].notna().sum()),'of',len(c))
