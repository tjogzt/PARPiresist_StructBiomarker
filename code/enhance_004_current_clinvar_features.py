#!/usr/bin/env python3
"""PARP-ENHANCE-004 C1b: build time-independent ClinVar validation set (after 2026-05-15).
Source: ClinVar variant_summary.txt.gz downloaded 2026-12-15 (md5 2695614285848a7e59f03cce90280fc3).
Criteria: GRCh38; BRCA1/2; clinical significance Pathogenic/Likely pathogenic/Pathogenic-Likely pathogenic or
Benign/Likely benign/Benign-Likely benign; ReviewStatus expert panel or multiple submitters no conflicts;
LastEvaluated > 2026-05-15; not in 630 dedup training set; dedup Gene+AA_Change keeping highest Review_score
then smallest numeric ClinVar AlleleID.
"""
import pandas as pd, numpy as np, re, importlib.util, hashlib
from pathlib import Path
ROOT=Path('/Users/taozhu/jcode/PARPiresist_StructBiomarker'); OUT=ROOT/'results/enhance_004'; OUT.mkdir(exist_ok=True,parents=True)
src_path=ROOT/'data/external/clinvar_20261215/brca_rows.tsv'
b=pd.read_csv(src_path,sep='\t',dtype=str).rename(columns={'#AlleleID':'AlleleID'})
b['LastEval']=pd.to_datetime(b['LastEvaluated'],errors='coerce',format='%b %d, %Y')
b['AA_Change']=b['Name'].str.extract(r'\(p\.([A-Z][a-z]{2}\d+[A-Z][a-z]{2})\)')[0]
x=b[b.Assembly=='GRCh38'].copy()
sig_map={'Pathogenic':1,'Likely pathogenic':1,'Pathogenic/Likely pathogenic':1,'Benign':0,'Likely benign':0,'Benign/Likely benign':0}
x=x[x.ClinicalSignificance.isin(sig_map)].copy(); x['Label']=x.ClinicalSignificance.map(sig_map)
print('after significance',len(x))
x=x[x.ReviewStatus.isin(['reviewed by expert panel','criteria provided, multiple submitters, no conflicts'])].copy(); print('after review',len(x))
x=x[x.LastEval>pd.Timestamp('2026-05-15')].copy(); print('after date',len(x))
x=x[x.AA_Change.notna()].copy(); print('after protein-change parse',len(x))
x=x[~x.AA_Change.str.contains('Ter',na=False)].copy(); print('after excluding nonsense (Ter)',len(x))
tr=pd.read_csv(ROOT/'data/processed/dedup_v1/features_brca_dedup_v1.csv'); trset=set(tr.AA_Change)
x=x[~x.AA_Change.isin(trset)].copy(); print('after exclude training overlap',len(x))
x['Review_score']=np.where(x.ReviewStatus=='reviewed by expert panel',4,3); x['ClinVar_ID']=x['AlleleID'].astype(str); x['_cidnum']=pd.to_numeric(x.ClinVar_ID,errors='coerce')
x=x.sort_values(['Review_score','_cidnum'],ascending=[False,True]).drop_duplicates(['GeneSymbol','AA_Change'])
x=x.rename(columns={'GeneSymbol':'Gene'}); x['Gene']=x['Gene'].str.strip()
x['Position']=x['AA_Change'].str.extract(r'(\d+)')[0].astype(int)
print('unique after dedup',len(x),x.Label.value_counts().to_dict())
# features
spec=importlib.util.spec_from_file_location('domain_annotation', ROOT/'code/domain_annotation.py'); da=importlib.util.module_from_spec(spec); spec.loader.exec_module(da)
src=(ROOT/'code/blosum_grantham_score.py').read_text(); ns={}; exec(src.split('BASE =')[0],ns); BLOSUM62=ns['BLOSUM62']; GRANTHAM=ns['GRANTHAM']; AA3TO1=ns['AA_3TO1']
rows=[]
for r in x.itertuples():
    mm=re.match(r'^([A-Za-z]{3})(\d+)([A-Za-z]{3})$',str(r.AA_Change)); ref3,pos,alt3=mm.groups(); ref1=AA3TO1.get(ref3); alt1=AA3TO1.get(alt3)
    anc='p.'+r.AA_Change
    dom,imp=da.get_domain(r.Gene,int(pos)); inf=da.is_functional_domain(r.Gene,int(pos)); ppi,_=da.is_ppi_interface(r.Gene,int(pos))
    rows.append(dict(Gene=r.Gene,AA_Change=anc,Position=int(pos),ref1=ref1,alt1=alt1,Label=int(r.Label),ClinVar_ID=r.ClinVar_ID,ClinicalSignificance=r.ClinicalSignificance,ReviewStatus=r.ReviewStatus,Review_score=int(r.Review_score),LastEvaluated=r.LastEvaluated,
      BLOSUM62=BLOSUM62.get((ref1,alt1),np.nan),Grantham=GRANTHAM.get((ref1,alt1),np.nan),Combined_score=-BLOSUM62.get((ref1,alt1),np.nan)+GRANTHAM.get((ref1,alt1),np.nan)/200.0,
      Domain=dom,Domain_importance=imp,In_functional_domain=inf,Is_PPI_interface=ppi))
out=pd.DataFrame(rows)
out.to_csv(OUT/'clinvar_new_variants_features.csv',index=False)
print('feature table',len(out),out.Label.value_counts().to_dict(),'missing',out[['BLOSUM62','Grantham','Combined_score','Domain_importance','In_functional_domain','Is_PPI_interface']].isna().sum().to_dict())
print('input sha256',hashlib.sha256(src_path.read_bytes()).hexdigest())
print('gene x label',pd.crosstab(out.Gene,out.Label).to_dict())
