"""
Step 3: Feature Integration Pipeline
Annotates all ClinVar high-confidence missense variants with:
- Domain location & importance
- PPI interface status
- Review confidence score
- Merged FoldX ΔΔG (where available from existing data)
"""

import csv
import re

# Import domain annotation
import sys
sys.path.insert(0, '~/jcode/PARPiresist_StructBiomarker/code')
from domain_annotation import get_domain, is_functional_domain, is_ppi_interface

BASE = '~/jcode/PARPiresist_StructBiomarker'

# Load new ClinVar variants
new_variants = []
with open(f'{BASE}/data/processed/clinvar_missense_highconf.csv') as f:
    for r in csv.DictReader(f):
        new_variants.append(r)
print(f"New ClinVar high-conf variants: {len(new_variants)}")

# Load existing 172 variant features (with FoldX DDG)
existing = {}
with open(f'{BASE}/data/processed/features_172_variants.csv') as f:
    for r in csv.DictReader(f):
        # Parse position from Mutation string (p.G1771C -> 1771)
        m = re.match(r'p\.([A-Z][a-z]?)(\d+)([A-Z][a-z]?)', r['Mutation'])
        if m:
            key = (r['Gene'], int(m.group(2)))
            existing[key] = {
                'ddg': float(r['DDG_Precise']) if r['DDG_Precise'] else None,
                'domain_172': r['Domain'],
                'ddg_category': r['DDG_category'],
            }
print(f"Existing 172 variant positions with DDG: {len(existing)}")

# Build integrated feature matrix
features = []
overlap_with_ddg = 0
new_only = 0

for r in new_variants:
    gene = r['Gene']
    pos = int(r['_pos'])
    key = (gene, pos)
    
    # Domain annotation
    domain_name, domain_importance = get_domain(gene, pos)
    in_func_domain = 1 if domain_name != 'Other' else 0
    is_ppi, ppi_partner = is_ppi_interface(gene, pos)
    
    # Review confidence score
    review = r['ReviewStatus']
    if 'expert panel' in review:
        review_score = 4
    elif 'multiple submitters' in review:
        review_score = 3
    elif 'single submitter' in review:
        review_score = 1
    else:
        review_score = 0
    
    # Get existing DDG if available
    ddg = None
    ddg_source = 'missing'
    if key in existing:
        ddg = existing[key]['ddg']
        ddg_source = 'existing_foldx'
        overlap_with_ddg += 1
    
    # Label
    label = 1 if r['Label'] == 'Pathogenic' else 0
    
    features.append({
        'Gene': gene,
        'Position': pos,
        'Ref_AA': r['_ref_aa'],
        'Alt_AA': r['_alt_aa'],
        'AA_Change': r['AA_Change'],
        'Domain': domain_name,
        'Domain_importance': domain_importance,
        'In_functional_domain': in_func_domain,
        'Is_PPI_interface': is_ppi,
        'PPI_partner': ppi_partner,
        'Review_score': review_score,
        'Review_status': review,
        'DDG': ddg,
        'DDG_source': ddg_source,
        'Label': label,
        'Label_name': r['Label'],
        'ClinVar_ID': r['ClinVar_ID'],
    })

print(f"\nTotal integrated variants: {len(features)}")
print(f"  With existing DDG: {overlap_with_ddg}")
print(f"  Without DDG: {len(features) - overlap_with_ddg}")

# Label distribution
labels = {}
for f in features:
    labels[f['Label_name']] = labels.get(f['Label_name'], 0) + 1
print(f"  Pathogenic: {labels.get('Pathogenic', 0)}")
print(f"  Benign: {labels.get('Benign', 0)}")

# Domain distribution
domains = {}
for f in features:
    d = f['Domain']
    domains[d] = domains.get(d, 0) + 1
print(f"\nDomain distribution:")
for d, c in sorted(domains.items(), key=lambda x: -x[1]):
    print(f"  {d}: {c}")

# Save features
with open(f'{BASE}/data/processed/features_integrated.csv', 'w', newline='') as f:
    fieldnames = ['Gene','Position','Ref_AA','Alt_AA','AA_Change','Domain',
                  'Domain_importance','In_functional_domain','Is_PPI_interface',
                  'PPI_partner','Review_score','Review_status','DDG','DDG_source',
                  'Label','Label_name','ClinVar_ID']
    writer = csv.DictWriter(f, fieldnames=fieldnames)
    writer.writeheader()
    writer.writerows(features)

print(f"\n✅ Saved {len(features)} integrated features to data/processed/features_integrated.csv")
