#!/usr/bin/env python3
"""PARP-ENHANCE-004: source data + supplementary figures for calibration and external validation."""
import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from sklearn.metrics import roc_curve, roc_auc_score
from pathlib import Path
ROOT=Path('/Users/taozhu/jcode/PARPiresist_StructBiomarker'); OUT=ROOT/'results/enhance_004'; FIG=OUT/'figures'; FIG.mkdir(parents=True,exist_ok=True)
# calibration curve
cb=pd.read_csv(OUT/'calibration_bins.csv'); sm=pd.read_csv(OUT/'calibration_summary.csv').iloc[0]
fig,ax=plt.subplots(figsize=(4.4,4.2))
yerr=[cb.observed_fraction-cb.ci_low, cb.ci_high-cb.observed_fraction]
ax.errorbar(cb.mean_pred,cb.observed_fraction,yerr=yerr,fmt='o-',color='#1f4e79',capsize=3,label='Observed (95% Wilson CI)')
ax.plot([0,1],[0,1],'--',color='grey',label='Perfect calibration')
ax.set_xlim(0,1); ax.set_ylim(0,1); ax.set_xlabel('Mean predicted probability (seed-mean OOF)'); ax.set_ylabel('Observed fraction pathogenic')
ax.set_title('Calibration: six-feature model (630 variants)',fontsize=9)
ax.text(0.04,0.96,f'Slope = {sm.calibration_slope:.2f}\nIntercept = {sm.calibration_intercept:.2f}\nECE = {sm.ece_equal_frequency_10bin:.3f}\nBrier = {sm.brier:.3f}',va='top',fontsize=7,transform=ax.transAxes)
ax.legend(fontsize=6,loc='lower right'); ax.spines[['top','right']].set_visible(False)
fig.tight_layout(); fig.savefig(FIG/'FigS3_calibration_reliability.pdf'); fig.savefig(FIG/'FigS3_calibration_reliability.png',dpi=300); plt.close(fig)
cb.to_csv(FIG/'FigS3_calibration_reliability_source_data.csv',index=False)
# external validation ROC source
def roc_data(y,p):
    fpr,tpr,_=roc_curve(y,p); return pd.DataFrame({'fpr':fpr,'tpr':tpr,'label':np.r_[1,np.zeros(len(fpr)-1)]})
sge=pd.read_csv(OUT/'sge_predictions.csv'); s=sge[(~sge.in_630)&(sge.func_class_source.isin(['FUNC','LOF']))].copy(); s['y']=(s.func_class_source=='LOF').astype(int)
cv=pd.read_csv(OUT/'clinvar_new_predictions.csv')
r1=roc_data(s.y.values,s.pred_prob.values); r1['panel']='SGE non-overlap (FUNC/LOF)'; r1['auc']=roc_auc_score(s.y,s.pred_prob)
r2=roc_data(cv.Label.values,cv.pred_prob.values); r2['panel']='New ClinVar after 2026-05-15 (not in 630)'; r2['auc']=roc_auc_score(cv.Label,cv.pred_prob)
pd.concat([r1,r2]).to_csv(FIG/'FigS4_external_validation_source_data.csv',index=False)
fig,ax=plt.subplots(1,2,figsize=(8.2,3.7))
for a,(rob,col,title) in zip(ax,[(r1,'#c0392b','SGE non-overlap (n=1508)'),(r2,'#2e6da4','New ClinVar after 2026-05-15 (n=69)')]):
    a.plot(rob.fpr,rob.tpr,color=col,lw=1.8); a.plot([0,1],[0,1],'--',color='grey',lw=1)
    a.set_xlabel('1 - specificity'); a.set_ylabel('Sensitivity'); a.set_title(title,fontsize=9); a.text(0.95,0.06,f'AUC = {rob.auc.iloc[0]:.3f}',ha='right',fontsize=9,transform=a.transAxes)
    a.spines[['top','right']].set_visible(False); a.set_xlim(0,1); a.set_ylim(0,1)
fig.tight_layout(); fig.savefig(FIG/'FigS4_external_validation.pdf'); fig.savefig(FIG/'FigS4_external_validation.png',dpi=300); plt.close(fig)
print('figures written:',list(FIG.iterdir())[:10])
