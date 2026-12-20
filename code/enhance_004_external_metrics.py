#!/usr/bin/env python3
"""PARP-ENHANCE-004 C1a: SGE external validation metrics."""
import pandas as pd, numpy as np
from sklearn.metrics import roc_auc_score, average_precision_score, brier_score_loss
from pathlib import Path
ROOT=Path('/Users/taozhu/jcode/PARPiresist_StructBiomarker'); OUT=ROOT/'results/enhance_004'
d=pd.read_csv(OUT/'sge_predictions.csv')
print('total SGE unique',len(d),'in630',int(d.in_630.sum()))
sets={
 'primary_nonoverlap_source': d[(~d.in_630) & (d.func_class_source.isin(['FUNC','LOF']))].copy(),
 'sensitivity_overlap_included_source': d[d.func_class_source.isin(['FUNC','LOF'])].copy(),
 'sensitivity_nonoverlap_resolved': d[(~d.in_630) & (d.func_class_resolved.isin(['FUNC','LOF']))].copy(),
 'sensitivity_overlap_resolved': d[d.func_class_resolved.isin(['FUNC','LOF'])].copy(),
}
rng=np.random.default_rng(20261220)
def auc_ci(y,p,nboot=2000):
    y=np.asarray(y); p=np.asarray(p); n=len(y); vals=[]
    for _ in range(nboot):
        idx=rng.integers(0,n,n); yy=y[idx]
        if len(np.unique(yy))<2: continue
        vals.append(roc_auc_score(yy,p[idx]))
    return np.percentile(vals,[2.5,97.5])
rows=[]
for name,x in sets.items():
    # label: LOF=1 (pathogenic-like), FUNC=0 (benign-like)
    cls = 'func_class_source' if 'source' in name else 'func_class_resolved'
    x=x.copy(); x['y']=(x[cls]=='LOF').astype(int)
    y=x.y.values; p=x.pred_prob.values
    pred=(p>0.5).astype(int)
    TP=((pred==1)&(y==1)).sum(); FN=((pred==0)&(y==1)).sum(); TN=((pred==0)&(y==0)).sum(); FP=((pred==1)&(y==0)).sum()
    auc=roc_auc_score(y,p); pr=average_precision_score(y,p); brier=brier_score_loss(y,p)
    lo,hi=auc_ci(y,p)
    sens=TP/(TP+FN) if TP+FN else np.nan; spec=TN/(TN+FP) if TN+FP else np.nan
    rows.append(dict(analysis=name,n=len(x),n_FUNC=int((y==0).sum()),n_LOF=int((y==1).sum()),n_INT=int((x[cls]=='INT').sum()),
        auc=auc,auc_lo=lo,auc_hi=hi,pr_auc=pr,sensitivity=sens,specificity=spec,brier=brier,TP=int(TP),FN=int(FN),TN=int(TN),FP=int(FP),
        predicted_gt05=int(pred.sum()),highconf_n=int(x.high_confidence.sum()) if 'high_confidence' in x else np.nan))
res=pd.DataFrame(rows)
res.to_csv(OUT/'sge_metrics_summary.csv',index=False)
print(res.round(4).to_string(index=False))
# predicted probability summary by class for primary
x=sets['primary_nonoverlap_source'].copy(); x['y']=(x.func_class_source=='LOF').astype(int)
print('\nPrimary pred_prob by class:')
print(x.groupby('func_class_source')['pred_prob'].agg(['count','mean','median','min','max']).round(4).to_string())
# high-confidence class distribution
print('\nPrimary predicted class x SGE class:')
print(pd.crosstab(x.func_class_source, x['pred_class_0.5']).to_string())
print('high-confidence among primary by SGE class:', x.groupby('func_class_source')['high_confidence'].mean().round(4).to_dict())
# Coverage in non-overlap
print('\nPrimary non-overlap: SGE variants in630 excluded',int(d.in_630.sum()),'discordant excluded',int((d.func_class_source=='DISCORDANT').sum()))
