"""
Part B v2: VUS Extraction - Fixed to parse Name column for protein change
"""
import gzip, csv, re, sys
sys.path.insert(0, '~/jcode/PARPiresist_StructBiomarker/code')
from domain_annotation import get_domain, is_functional_domain, is_ppi_interface
from blosum_grantham_score import BLOSUM62, GRANTHAM, AA_3TO1

BASE = '~/jcode/PARPiresist_StructBiomarker'
AA_3LETTER = {'Ala','Arg','Asn','Asp','Cys','Gln','Glu','Gly','His','Ile','Leu','Lys','Met','Phe','Pro','Ser','Thr','Trp','Tyr','Val'}
pat = re.compile(r'\(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)')

print("Extracting BRCA1/2 VUS from ClinVar TSV...")
tsv_path = f'{BASE}/data/external/clinvar.tsv.gz'
vus_variants = []
total = 0

with gzip.open(tsv_path, 'rt') as f:
    f.readline()
    for line in f:
        total += 1
        parts = line.strip().split('\t')
        if len(parts) < 26:
            continue
        
        gene = parts[4]
        if gene not in ('BRCA1', 'BRCA2'):
            continue
        
        var_type = parts[1]
        if var_type != 'single nucleotide variant':
            continue
        
        # Parse protein change from Name column (column 2)
        name = parts[2]
        m = pat.search(name)
        if not m:
            continue
        
        ref_aa, pos_str, alt_aa = m.group(1), m.group(2), m.group(3)
        if alt_aa == 'Ter' or ref_aa not in AA_3LETTER or ref_aa == alt_aa:
            continue
        
        sig = parts[6]
        review = parts[24]
        last_eval = parts[8]
        
        sig_lower = sig.lower()
        if 'uncertain' in sig_lower:
            label = 'VUS'
        elif 'conflicting' in sig_lower:
            label = 'Conflict'
        elif 'pathogenic' in sig_lower or 'likely pathogenic' in sig_lower:
            label = 'Pathogenic'
        elif 'benign' in sig_lower or 'likely benign' in sig_lower:
            label = 'Benign'
        else:
            continue
        
        review_lower = review.lower()
        if 'expert panel' in review_lower:
            review_score = 4
        elif 'multiple submitter' in review_lower:
            review_score = 3
        elif 'single submitter' in review_lower:
            review_score = 1
        else:
            review_score = 0
        
        aapos = int(pos_str)
        entry = {
            'Gene': gene, 'AA_Change': f'p.{ref_aa}{aapos}{alt_aa}',
            '_ref_aa': ref_aa, '_pos': aapos, '_alt_aa': alt_aa,
            'Label': label, 'ClinicalSignificance': sig,
            'Review_score': review_score, 'ReviewStatus': review,
            'LastEvaluated': last_eval,
        }
        
        if label == 'VUS':
            vus_variants.append(entry)

print(f"\nTotal TSV lines: {total:,}")
print(f"BRCA1/2 VUS: {len(vus_variants)}")

if len(vus_variants) == 0:
    print("ERROR: No VUS found!")
    sys.exit(1)

# Compute features
print("Computing features...")
for v in vus_variants:
    gene = v['Gene']; pos = v['_pos']
    ref_1 = AA_3TO1.get(v['_ref_aa'], v['_ref_aa'])
    alt_1 = AA_3TO1.get(v['_alt_aa'], v['_alt_aa'])
    
    blosum = BLOSUM62.get((ref_1, alt_1), 0)
    grantham = GRANTHAM.get((ref_1, alt_1), 0)
    dom_name, dom_imp = get_domain(gene, pos)
    is_ppi, ppi_partner = is_ppi_interface(gene, pos)
    
    v['BLOSUM62'] = blosum
    v['Grantham'] = grantham
    v['Combined_score'] = -blosum + grantham / 200.0
    v['Domain'] = dom_name
    v['Domain_importance'] = dom_imp
    v['In_functional_domain'] = 1 if dom_name != 'Other' else 0
    v['Is_PPI_interface'] = is_ppi
    v['PPI_partner'] = ppi_partner

# Save
vus_path = f'{BASE}/data/processed/brca_vus_with_features.csv'
with open(vus_path, 'w', newline='') as f:
    writer = csv.DictWriter(f, fieldnames=list(vus_variants[0].keys()))
    writer.writeheader()
    writer.writerows(vus_variants)
print(f"✅ Saved {len(vus_variants)} VUS to {vus_path}")

# Summary
import numpy as np
for feat in ['BLOSUM62', 'Grantham', 'Combined_score']:
    vals = [float(v[feat]) for v in vus_variants]
    print(f"  {feat}: {np.mean(vals):.3f} ± {np.std(vals):.3f}")
