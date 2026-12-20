#!/usr/bin/env python3
"""PARP-ENHANCE-005: package SGE comparator/FoldX/domain results as S30-S34."""
import pandas as pd, numpy as np
from pathlib import Path
ROOT=Path('/Users/taozhu/jcode/PARPiresist_StructBiomarker'); OUT=ROOT/'results/enhance_005'; TF=ROOT/'submission_preparation/my_manuscript/tables_final'; OUT.mkdir(exist_ok=True,parents=True)
# S30 comparator panel
auc=pd.read_csv(OUT/'sge_comparator_auc.csv'); diff=pd.read_csv(OUT/'sge_comparator_paired_differences.csv')
rows=[]
for r in auc.itertuples():
    d=diff[diff.comparator==r.comparator].iloc[0]
    rows.append(dict(comparator=r.comparator,n_matched=int(r.n_matched),n_FUNC=int(r.n_FUNC),n_LOF=int(r.n_LOF),coverage_pct=float(r.coverage_pct),AUC_comparator=float(r.AUC_comparator),AUC_comparator_lo=float(r.AUC_comparator_lo),AUC_comparator_hi=float(r.AUC_comparator_hi),AUC_six_feature_same_set=float(r.AUC_six_feature_same_set),AUC_six_feature_lo=float(r.AUC_six_feature_lo),AUC_six_feature_hi=float(r.AUC_six_feature_hi),delta_AUC_model_minus_comparator=float(d.delta_AUC_model_minus_comparator),delta_CI_low=float(d.delta_CI_low),delta_CI_high=float(d.delta_CI_high),note='higher score = more pathogenic/deleterious'))
rows.append(dict(comparator='EVE',n_matched=0,n_FUNC=np.nan,n_LOF=np.nan,coverage_pct=0.0,AUC_comparator=np.nan,AUC_comparator_lo=np.nan,AUC_comparator_hi=np.nan,AUC_six_feature_same_set=np.nan,AUC_six_feature_lo=np.nan,AUC_six_feature_hi=np.nan,delta_AUC_model_minus_comparator=np.nan,delta_CI_low=np.nan,delta_CI_high=np.nan,note='not available from MyVariant.info/dbNSFP; no approximation'))
pd.DataFrame(rows).to_csv(TF/'Supplementary_Table_S30_SGE_comparator_panel.csv',index=False)
# S31 FoldX SGE metrics
pd.read_csv(OUT/'sge_foldx_subset_metrics.csv').to_csv(TF/'Supplementary_Table_S31_FoldX_SGE_validation_metrics.csv',index=False)
# S32 FoldX SGE per-variant
x=pd.read_csv(OUT/'sge_foldx_subset.csv'); keep=[c for c in ['Gene','AA_Change','protein_variant_1letter','Position','Domain','Domain_importance','In_functional_domain','Is_PPI_interface','BLOSUM62','Grantham','Combined_score','func_class_source','func_class_resolved','func_score_mean','n_records','in_630','pred_prob','pred_class_0.5','high_confidence','foldx_ddg','foldx_sd'] if c in x.columns]
x[keep].to_csv(TF/'Supplementary_Table_S32_FoldX_SGE_variant_predictions.csv',index=False)
# S33 domain model
pd.read_csv(OUT/'sge_domain_model_performance.csv').to_csv(TF/'Supplementary_Table_S33_SGE_domain_performance.csv',index=False)
# S34 protein-level comparator scores for primary SGE
sge=pd.read_csv(ROOT/'results/enhance_004/sge_predictions.csv'); prim=sge[(~sge.in_630)&(sge.func_class_source.isin(['FUNC','LOF']))].copy()
comp=pd.read_csv(OUT/'sge_primary_comparator_scores_by_protein.csv')
am=pd.read_csv(ROOT/'data/processed/AlphaMissense_BRCA1_BRCA2.tsv.gz',sep='\t',comment='#',header=None,names=['chr','pos','ref','alt','assembly','uniprot','transcript','protein_variant','am_score','am_class'],dtype={'protein_variant':str})
am=am[am.uniprot=='P38398'].drop_duplicates('protein_variant')[['protein_variant','am_score','am_class']]
prim['protein_variant']=prim['protein_variant_1letter'].str[2:]
u=prim[['Gene','AA_Change','protein_variant','Position','func_class_source','pred_prob']].merge(comp[['AA_Change','n_records','REVEL','BayesDel','ClinPred','EVE']],on='AA_Change',how='left').merge(am,on='protein_variant',how='left').rename(columns={'am_score':'AlphaMissense_official_score','am_class':'AlphaMissense_official_class'})
u.to_csv(TF/'Supplementary_Table_S34_SGE_variant_comparator_scores.csv',index=False)
print('wrote S30-S34'); 
for f in sorted(TF.glob('Supplementary_Table_S3[0-4]_*.csv')): print(f.name,len(pd.read_csv(f)))
