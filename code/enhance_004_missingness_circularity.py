#!/usr/bin/env python3
"""PARP-ENHANCE-004 C5: FoldX computability/missingness and label-circularity observables."""
import pandas as pd, numpy as np, re
from scipy.stats import fisher_exact, chi2_contingency
from pathlib import Path
ROOT=Path('/Users/taozhu/jcode/PARPiresist_StructBiomarker'); OUT=ROOT/'results/enhance_004'
d=pd.read_csv(ROOT/'data/processed/dedup_v1/features_brca_dedup_v1.csv'); fx=pd.read_csv(ROOT/'results/foldx_fair_merged.csv')
AA3TO1={'Ala':'A','Arg':'R','Asn':'N','Asp':'D','Cys':'C','Gln':'Q','Glu':'E','Gly':'G','His':'H','Ile':'I','Leu':'L','Lys':'K','Met':'M','Phe':'F','Pro':'P','Ser':'S','Thr':'T','Trp':'W','Tyr':'Y','Val':'V'}
def split(aa):
    mm=re.match(r'^p\.([A-Za-z]{3})(\d+)([A-Za-z]{3})$',str(aa)); return mm.groups() if mm else (None,None,None)
d['fx_key']=[f'{r.Gene}|{r.Position}|{AA3TO1.get(split(r.AA_Change)[0],"?")}|{AA3TO1.get(split(r.AA_Change)[2],"?")}' for r in d.itertuples()]
fx['fx_key']=fx['Gene']+'|'+fx['Position'].astype(str)+'|'+fx['ref1'].astype(str)+'|'+fx['alt1'].astype(str)
d['foldx_computable']=d.fx_key.isin(set(fx.fx_key)).astype(int)
assert d.foldx_computable.sum()==167
# label
tab=pd.crosstab(d.Label,d.foldx_computable); print(tab)
a=int(tab.loc[1,1]); b=int(tab.loc[1,0]); c=int(tab.loc[0,1]); e=int(tab.loc[0,0])
OR,p=fisher_exact([[a,b],[c,e]]); print('path vs benign OR',OR,'p',p)
label=pd.DataFrame([dict(group='pathogenic',n=a+b,foldx_computable=a,prop_computable=a/(a+b)),dict(group='benign',n=c+e,foldx_computable=c,prop_computable=c/(c+e)),dict(fisher_or=OR,fisher_p=p)])
label.to_csv(OUT/'foldx_missingness_label.csv',index=False)
# domain
dom=d.groupby('Domain').agg(n=('foldx_computable','size'),foldx_computable=('foldx_computable','sum'),n_pathogenic=('Label','sum')).reset_index()
dom['prop_computable']=dom.foldx_computable/dom.n; dom['n_benign']=dom.n-dom.n_pathogenic
dom=dom.sort_values('n',ascending=False); dom.to_csv(OUT/'foldx_missingness_domain.csv',index=False); print(dom.round(3).to_string(index=False))
# disorder proxy: Other vs annotated domains
d['region']=np.where(d.Domain=='Other','Other (unannotated proxy)','Annotated functional domain')
reg=d.groupby('region').agg(n=('foldx_computable','size'),foldx_computable=('foldx_computable','sum')).reset_index(); reg['prop_computable']=reg.foldx_computable/reg.n; reg.to_csv(OUT/'foldx_missingness_disorder_proxy.csv',index=False); print(reg.round(3).to_string(index=False))
# review score distribution training vs unique VUS
v=pd.read_csv(ROOT/'results/dedup_v1_rerun/vus_predictions_4models_v1.csv')
tr=d.Review_score.value_counts(normalize=True).sort_index(); vu=v.Review_score.value_counts(normalize=True).sort_index()
rs=pd.DataFrame({'score':sorted(set(tr.index)|set(vu.index))})
rs['training_n']=[int((d.Review_score==s).sum()) for s in rs.score]; rs['training_pct']=100*rs.training_n/len(d)
rs['vus_n']=[int((v.Review_score==s).sum()) for s in rs.score]; rs['vus_pct']=100*rs.vus_n/len(v)
print('\nReview_score distribution:'); print(rs.round(2).to_string(index=False)); rs.to_csv(OUT/'review_score_training_vs_vus.csv',index=False)
# chi-square (scores present in both 3,4; plus all categories) - descriptive
tab2=np.array([[rs.training_n.iloc[i],rs.vus_n.iloc[i]] for i in range(len(rs))])
print('chi2',chi2_contingency(tab2)[:2])
# FoldX subset label distribution for reference
print('\nFoldX subset label:',d[d.foldx_computable==1].Label.value_counts().to_dict())
