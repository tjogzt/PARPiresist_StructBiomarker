#!/usr/bin/env python3
"""PARP-ENHANCE-004 C2: calibration and fixed-threshold utility from 30-seed mean OOF probabilities."""
import pandas as pd, numpy as np, statsmodels.api as sm
from sklearn.metrics import roc_auc_score, brier_score_loss, average_precision_score
from pathlib import Path
ROOT=Path('/Users/taozhu/jcode/PARPiresist_StructBiomarker'); OUT=ROOT/'results/enhance_004'; (OUT/'figures').mkdir(exist_ok=True)
m=pd.read_csv(OUT/'oof_seed_mean_predictions.csv')
per=pd.read_csv(OUT/'oof_predictions_per_seed.csv')
# reproduce per-seed AUC summary
au=[]
for s,g in per.groupby('seed'):
    au.append(np.mean([roc_auc_score(h.Label,h.pred_prob) for _,h in g.groupby('fold')]))
au=np.array(au)
print('per-fold-AUC mean over seeds %.4f sd %.4f'%(au.mean(),au.std(ddof=1)))
y=m.Label.values.astype(int); p=m.seed_mean_prob.values.astype(float)
print('seed-mean OOF AUC %.4f  PR-AUC %.4f  Brier %.4f'%(roc_auc_score(y,p),average_precision_score(y,p),brier_score_loss(y,p)))
# calibration logistic regression: y ~ logit(p)
eps=1e-6; pclip=np.clip(p,eps,1-eps); lp=np.log(pclip/(1-pclip))
fit=sm.Logit(y, sm.add_constant(lp)).fit(disp=0)
intercept=float(fit.params[0]); slope=float(fit.params[1])
print('calibration intercept %.4f slope %.4f'%(intercept,slope))
# equal-frequency 10 bins
bins=pd.qcut(p, q=10, labels=False, duplicates='drop')
rows=[]
for b in sorted(pd.unique(bins)):
    idx=bins==b; n=idx.sum(); om=p[idx].mean(); obs=y[idx].mean()
    # Wilson 95% CI for observed fraction
    z=1.959964; denom=1+z*z/n; centre=(obs+z*z/(2*n))/denom; half=z*np.sqrt(obs*(1-obs)/n+z*z/(4*n*n))/denom
    rows.append(dict(bin=int(b)+1,n=int(n),mean_pred=om,observed_fraction=obs,ci_low=max(0,centre-half),ci_high=min(1,centre+half)))
cb=pd.DataFrame(rows); cb['abs_calibration_gap']=(cb.observed_fraction-cb.mean_pred).abs(); cb['weight']=cb.n/len(m)
ece=(cb.weight*cb.abs_calibration_gap).sum()
print('ECE (10 equal-frequency bins) %.4f; bins %d'%(ece,len(cb)))
cb.to_csv(OUT/'calibration_bins.csv',index=False)
summary=pd.DataFrame([dict(n=len(m),n_pathogenic=int((y==1).sum()),n_benign=int((y==0).sum()),auc=roc_auc_score(y,p),pr_auc=average_precision_score(y,p),brier=brier_score_loss(y,p),calibration_intercept=intercept,calibration_slope=slope,ece_equal_frequency_10bin=ece,n_bins=len(cb),per_seed_auc_mean=au.mean(),per_seed_auc_sd=au.std(ddof=1),n_seeds=len(au))])
summary.to_csv(OUT/'calibration_summary.csv',index=False)
# threshold utility
def roc_metrics(y,predpos):
    predpos=predpos.astype(bool)
    TP=int(((predpos)&(y==1)).sum()); FP=int(((predpos)&(y==0)).sum()); TN=int(((~predpos)&(y==0)).sum()); FN=int(((~predpos)&(y==1)).sum())
    sens=TP/(TP+FN) if TP+FN else np.nan; spec=TN/(TN+FP) if TN+FP else np.nan
    ppv=TP/(TP+FP) if TP+FP else np.nan; npv=TN/(TN+FN) if TN+FN else np.nan
    return TP,FP,TN,FN,sens,spec,ppv,npv
th=[]
# 0.5 pathogenic positive
r=roc_metrics(y,(p>0.5)); th.append(dict(rule='p>0.50 = likely pathogenic',positive_class='pathogenic',TP=r[0],FP=r[1],TN=r[2],FN=r[3],sensitivity=r[4],specificity=r[5],ppv=r[6],npv=r[7],calls=int((p>0.5).sum())))
# 0.8 high-confidence pathogenic positive
r=roc_metrics(y,(p>0.8)); th.append(dict(rule='p>0.80 = high-confidence pathogenic',positive_class='pathogenic',TP=r[0],FP=r[1],TN=r[2],FN=r[3],sensitivity=r[4],specificity=r[5],ppv=r[6],npv=r[7],calls=int((p>0.8).sum())))
# 0.2 high-confidence benign: positive = benign (p<0.2); y_benign=1-y
yb=1-y; pb=(p<0.2)
TP=int((pb&(yb==1)).sum()); FP=int((pb&(yb==0)).sum()); TN=int(((~pb)&(yb==0)).sum()); FN=int(((~pb)&(yb==1)).sum())
sens=TP/(TP+FN); spec=TN/(TN+FP); ppv=TP/(TP+FP) if TP+FP else np.nan; npv=TN/(TN+FN) if TN+FN else np.nan
th.append(dict(rule='p<0.20 = high-confidence benign',positive_class='benign',TP=TP,FP=FP,TN=TN,FN=FN,sensitivity=sens,specificity=spec,ppv=ppv,npv=npv,calls=int(pb.sum())))
th=pd.DataFrame(th); th.to_csv(OUT/'threshold_table.csv',index=False)
print(th.round(4).to_string(index=False))
print('high-confidence overall (p>0.8 or p<0.2):',int(((p>0.8)|(p<0.2)).sum()),'/',len(m))
print('of high-confidence: pathogenic label',int((((p>0.8)|(p<0.2))&(y==1)).sum()),'benign label',int((((p>0.8)|(p<0.2))&(y==0)).sum()))
