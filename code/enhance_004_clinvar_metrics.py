#!/usr/bin/env python3
"""PARP-ENHANCE-004 C1b: time-independent ClinVar validation metrics (new classifications after 2026-05-15, not in 630)."""
import pandas as pd, numpy as np
from sklearn.metrics import roc_auc_score, average_precision_score, brier_score_loss
from pathlib import Path
ROOT=Path('/Users/taozhu/jcode/PARPiresist_StructBiomarker'); OUT=ROOT/'results/enhance_004'
d=pd.read_csv(OUT/'clinvar_new_predictions.csv'); y=d.Label.values.astype(int); p=d.pred_prob.values.astype(float); pred=(p>0.5).astype(int)
TP=int(((pred==1)&(y==1)).sum()); FN=int(((pred==0)&(y==1)).sum()); TN=int(((pred==0)&(y==0)).sum()); FP=int(((pred==1)&(y==0)).sum())
rng=np.random.default_rng(20261220); vals=[]
for _ in range(2000):
    idx=rng.integers(0,len(y),len(y)); yy=y[idx]
    if len(np.unique(yy))<2: continue
    vals.append(roc_auc_score(yy,p[idx]))
auc=roc_auc_score(y,p); lo,hi=np.percentile(vals,[2.5,97.5])
res=pd.DataFrame([dict(n=len(d),n_pathogenic=int((y==1).sum()),n_benign=int((y==0).sum()),auc=auc,auc_lo=lo,auc_hi=hi,pr_auc=average_precision_score(y,p),sensitivity=TP/(TP+FN),specificity=TN/(TN+FP),brier=brier_score_loss(y,p),TP=TP,FN=FN,TN=TN,FP=FP,predicted_gt05=int(pred.sum()),highconf_n=int(d.high_confidence.sum()),highconf_of_pathogenic=int(((d.high_confidence==1)&(y==1)).sum()),highconf_of_benign=int(((d.high_confidence==1)&(y==0)).sum()))])
res.to_csv(OUT/'clinvar_new_metrics.csv',index=False); print(res.round(4).to_string(index=False))
print('\nclass x predicted:'); print(pd.crosstab(d.Label,d['pred_class_0.5']).to_string())
print('\nby gene:')
for g,x in d.groupby('Gene'):
    if x.Label.nunique()==2:
        pp=x.pred_prob.values; yy=x.Label.values; pr=(pp>0.5).astype(int); print(g,'n',len(x),'path',int(yy.sum()),'benign',int((yy==0).sum()),'AUC',round(roc_auc_score(yy,pp),4),'sens',round(((pr==1)&(yy==1)).sum()/(yy==1).sum(),4),'spec',round(((pr==0)&(yy==0)).sum()/(yy==0).sum(),4))
print('\nLastEvaluated range/counts:',d.LastEvaluated.min(),d.LastEvaluated.max(),d.LastEvaluated.value_counts().head().to_dict())
