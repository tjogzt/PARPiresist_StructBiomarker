#!/usr/bin/env python3
"""PARP-ENHANCE-004: package C results as Supplementary Tables S20-S29 in tables_final."""
import pandas as pd, numpy as np
from pathlib import Path
ROOT=Path('/Users/taozhu/jcode/PARPiresist_StructBiomarker'); OUT=ROOT/'results/enhance_004'; TF=ROOT/'submission_preparation/my_manuscript/tables_final'
# S20
pd.read_csv(OUT/'sge_metrics_summary.csv').to_csv(TF/'Supplementary_Table_S20_SGE_external_validation.csv',index=False)
# S21 per-variant SGE predictions (CSV-only large)
cols=['Gene','protein_variant_1letter','AA_Change','Position','n_records','n_classes','func_class_source','func_class_resolved','func_score_mean','BLOSUM62','Grantham','Combined_score','Domain','Domain_importance','In_functional_domain','Is_PPI_interface','in_630','pred_prob','pred_class_0.5','high_confidence']
pd.read_csv(OUT/'sge_predictions.csv')[cols].to_csv(TF/'Supplementary_Table_S21_SGE_variant_predictions.csv',index=False)
# S22 time-independent new ClinVar variants
d=pd.read_csv(OUT/'clinvar_new_predictions.csv'); keep=['Gene','AA_Change','Position','Label','ClinVar_ID','ClinicalSignificance','ReviewStatus','Review_score','LastEvaluated','pred_prob','pred_class_0.5','high_confidence']
d[keep].to_csv(TF/'Supplementary_Table_S22_new_ClinVar_predictions.csv',index=False)
# S23 calibration bins
pd.read_csv(OUT/'calibration_bins.csv').to_csv(TF/'Supplementary_Table_S23_calibration_bins.csv',index=False)
# S24 threshold utility
pd.read_csv(OUT/'threshold_table.csv').to_csv(TF/'Supplementary_Table_S24_threshold_utility.csv',index=False)
# S25 subgroups long
g=pd.read_csv(OUT/'subgroup_gene.csv'); g['analysis']='Gene'; g['auc_reported']=True
dom=pd.read_csv(OUT/'subgroup_domain.csv'); dom['analysis']='Domain'
fx=pd.read_csv(OUT/'subgroup_foldx_availability.csv'); fx['analysis']='FoldX availability'; fx['auc_reported']=True
cols=['analysis','group','n','n_pathogenic','n_benign','auc','auc_lo','auc_hi','sensitivity','specificity','auc_reported']
sub=pd.concat([g,dom,fx],ignore_index=True)[cols]; sub.to_csv(TF/'Supplementary_Table_S25_subgroups.csv',index=False)
# S26 comparator panel merged
cov=pd.read_csv(OUT/'comparator_coverage.csv'); auc=pd.read_csv(OUT/'comparator_auc.csv'); diff=pd.read_csv(OUT/'comparator_paired_differences.csv')
rows=[]
for k in ['REVEL','BayesDel','ClinPred','EVE']:
    c=cov[cov.comparator==k].iloc[0]
    if k=='EVE':
        rows.append(dict(comparator=k,n_total=int(c.n_total),n_scored=0,coverage_pct=0.0,n_matched=0,AUC_comparator=np.nan,AUC_comparator_lo=np.nan,AUC_comparator_hi=np.nan,AUC_six_feature=np.nan,delta_AUC_six_minus_comparator=np.nan,delta_CI_low=np.nan,delta_CI_high=np.nan,note='not available from MyVariant.info/dbNSFP; bulk EVE not obtained'))
    else:
        a=auc[auc.comparator==k].iloc[0]; s=auc[auc.comparator=='Six-feature model (same matched set)'].iloc[0]; dd=diff[diff.comparator==k].iloc[0]
        rows.append(dict(comparator=k,n_total=int(c.n_total),n_scored=int(c.n_scored),coverage_pct=float(c.coverage_pct),n_matched=int(dd.n),AUC_comparator=float(a.AUC),AUC_comparator_lo=float(a.AUC_lo),AUC_comparator_hi=float(a.AUC_hi),AUC_six_feature=float(s.AUC),delta_AUC_six_minus_comparator=float(dd.delta_auc_model_minus_comparator),delta_CI_low=float(dd.ci_low),delta_CI_high=float(dd.ci_high),note='MyVariant.info dbNSFP; matched-allele scores; higher = more deleterious'))
comp=pd.DataFrame(rows); comp.to_csv(TF/'Supplementary_Table_S26_comparator_panel.csv',index=False)
# S27 FoldX missingness long
lab=pd.read_csv(OUT/'foldx_missingness_label.csv'); lab['analysis_type']='Label'; lab['group']=lab['group']; lab['n']=lab['n']; lab['foldx_computable']=lab['foldx_computable']; lab['prop_computable']=lab['prop_computable']; lab['n_pathogenic']=np.nan; lab['n_benign']=np.nan; lab['fisher_or']=lab.get('fisher_or',np.nan); lab['fisher_p']=lab.get('fisher_p',np.nan)
domm=pd.read_csv(OUT/'foldx_missingness_domain.csv'); domm['analysis_type']='Domain'; domm['group']=domm['Domain']; domm['fisher_or']=np.nan; domm['fisher_p']=np.nan
reg=pd.read_csv(OUT/'foldx_missingness_disorder_proxy.csv'); reg['analysis_type']='Region proxy (Other vs annotated)'; reg['group']=reg['region']; reg['n_pathogenic']=np.nan; reg['n_benign']=np.nan; reg['fisher_or']=np.nan; reg['fisher_p']=np.nan
cols=['analysis_type','group','n','n_pathogenic','n_benign','foldx_computable','prop_computable','fisher_or','fisher_p']
m=pd.concat([lab,domm,reg],ignore_index=True)[cols]; m.to_csv(TF/'Supplementary_Table_S27_FoldX_missingness.csv',index=False)
# S28 VUS-SGE
pd.read_csv(OUT/'vus_sge_overlap.csv').to_csv(TF/'Supplementary_Table_S28_VUS_SGE_overlap.csv',index=False)
# S29 VUS-postsnapshot ClinVar
pd.read_csv(OUT/'vus_postsnapshot_clinvar_summary.csv').to_csv(TF/'Supplementary_Table_S29_VUS_new_ClinVar_overlap.csv',index=False)
print('wrote S20-S29')
for f in sorted(TF.glob('Supplementary_Table_S2[0-9]_*.csv')): print(f.name, len(pd.read_csv(f)))
