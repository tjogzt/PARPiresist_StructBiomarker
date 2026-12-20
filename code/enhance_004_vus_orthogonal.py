#!/usr/bin/env python3
"""PARP-ENHANCE-004 C6: VUS primary predictions overlap with SGE functional calls and post-snapshot ClinVar reclassifications."""
import pandas as pd, numpy as np
from pathlib import Path
ROOT=Path('/Users/taozhu/jcode/PARPiresist_StructBiomarker'); OUT=ROOT/'results/enhance_004'
v=pd.read_csv(ROOT/'results/dedup_v1_rerun/vus_predictions_4models_v1.csv')
v['primary_prob']=v['Pred_Prob_BRCAonly_six']; v['primary_class']=np.where(v.primary_prob>0.5,'likely_pathogenic','likely_benign'); v['high_conf']=(v.primary_prob>0.8)|(v.primary_prob<0.2)
s=pd.read_csv(OUT/'sge_predictions.csv')
m=v.merge(s[['Gene','AA_Change','func_class_source','func_class_resolved']],on=['Gene','AA_Change'],how='inner')
rows=[]
for cls in ['likely_pathogenic','likely_benign']:
    x=m[m.primary_class==cls]
    rows.append(dict(primary_class=cls,total_vus=int((v.primary_class==cls).sum()),covered_by_sge=len(x),SGE_LOF=int((x.func_class_source=='LOF').sum()),SGE_FUNC=int((x.func_class_source=='FUNC').sum()),SGE_INT=int((x.func_class_source=='INT').sum()),SGE_DISCORDANT=int((x.func_class_source=='DISCORDANT').sum()),pct_LOF_of_all=round(100*(x.func_class_source=='LOF').sum()/max((v.primary_class==cls).sum(),1),2),pct_LOF_of_covered=round(100*(x.func_class_source=='LOF').sum()/max(len(x),1),2)))
res=pd.DataFrame(rows); res.to_csv(OUT/'vus_sge_overlap.csv',index=False); print(res.to_string(index=False))
# post-snapshot ClinVar reclassifications
cv=pd.read_csv(OUT/'clinvar_new_predictions.csv')
mm=v.merge(cv[['Gene','AA_Change','Label','ClinicalSignificance','LastEvaluated','pred_prob','pred_class_0.5']],on=['Gene','AA_Change'],how='inner',suffixes=('_vus','_cv'))
print('\nNew ClinVar variants overlapping VUS set:',len(mm),'of',len(cv))
ct=pd.crosstab(mm.primary_class,mm.Label_cv,margins=True); print(ct.to_string()); ct.to_csv(OUT/'vus_postsnapshot_clinvar_crosstab.csv')
# restrict to 607 likely pathogenic
lp=mm[mm.primary_class=='likely_pathogenic']; lb=mm[mm.primary_class=='likely_benign']
summ=pd.DataFrame([dict(subset='primary_likely_pathogenic (607)',overlap_n=len(lp),new_P_LP=int((lp.Label_cv==1).sum()),new_B_LB=int((lp.Label_cv==0).sum()),concordant=int((lp.Label_cv==1).sum()),agreement_pct=round(100*(lp.Label_cv==1).sum()/max(len(lp),1),1)),dict(subset='primary_likely_benign (4631)',overlap_n=len(lb),new_P_LP=int((lb.Label_cv==1).sum()),new_B_LB=int((lb.Label_cv==0).sum()),concordant=int((lb.Label_cv==0).sum()),agreement_pct=round(100*(lb.Label_cv==0).sum()/max(len(lb),1),1))]); summ.to_csv(OUT/'vus_postsnapshot_clinvar_summary.csv',index=False); print(summ.to_string(index=False))
# coverage: how many of 69 new not in snapshot VUS
print('new ClinVar not in VUS snapshot:',len(cv)-len(mm))
