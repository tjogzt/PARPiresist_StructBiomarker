"""
Part A v2: Corrected Pan-Gene HRD Variant Extraction
- Protein change is in Name column as (p.XxxNNNYyy)
- Column indices: GeneSymbol=4, ClinicalSignificance=6, Type=1, 
  ReviewStatus=24, Name=2, AlleleID=0 (after stripping #)
"""
import gzip, csv, re
from collections import Counter

BASE = '~/jcode/PARPiresist_StructBiomarker'
HRD_GENES = ['ATM', 'CHEK2', 'PALB2', 'BRIP1', 'RAD51C', 'RAD51D', 'BARD1', 'RAD51']
AA_3LETTER = {'Ala','Arg','Asn','Asp','Cys','Gln','Glu','Gly','His','Ile','Leu','Lys','Met','Phe','Pro','Ser','Thr','Trp','Tyr','Val'}

pat = re.compile(r'\(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)')
gene_variants = {g: [] for g in HRD_GENES}
total = 0

with gzip.open(f'{BASE}/data/external/clinvar.tsv.gz', 'rt') as f:
    f.readline()  # skip header
    for line in f:
        total += 1
        if total % 1000000 == 0:
            print(f"  {total:,} lines...")
        
        parts = line.strip().split('\t')
        if len(parts) < 26:
            continue
        
        gene = parts[4]
        if gene not in HRD_GENES:
            continue
        
        var_type = parts[1]
        if var_type != 'single nucleotide variant':
            continue
        
        name = parts[2]
        m = pat.search(name)
        if not m:
            continue
        
        ref_aa, pos_str, alt_aa = m.group(1), m.group(2), m.group(3)
        
        if alt_aa == 'Ter' or ref_aa not in AA_3LETTER or ref_aa == alt_aa:
            continue
        
        sig = parts[6]
        review = parts[24]
        chrom = parts[18]
        start = parts[19]
        allele_id = parts[0].lstrip('#')
        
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
        
        gene_variants[gene].append({
            'Gene': gene, 'AA_Change': f'p.{ref_aa}{pos_str}{alt_aa}',
            '_ref_aa': ref_aa, '_pos': int(pos_str), '_alt_aa': alt_aa,
            'Label': label, 'ClinicalSignificance': sig,
            'Review_score': review_score, 'ReviewStatus': review,
            'Chromosome': chrom, 'Position': start, 'AlleleID': allele_id,
            'Name_full': name,
        })

print(f"\nProcessed {total:,} TSV lines\n")

all_hc = []
for gene in HRD_GENES:
    variants = gene_variants[gene]
    labels = Counter(v['Label'] for v in variants)
    hc = [v for v in variants if v['Review_score'] >= 3 and v['Label'] in ('Pathogenic', 'Benign')]
    hc_labels = Counter(v['Label'] for v in hc)
    vus = [v for v in variants if v['Label'] == 'VUS']
    
    print(f"{gene}: total={len(variants)}, HC_P={hc_labels.get('Pathogenic',0)}, HC_B={hc_labels.get('Benign',0)}, VUS={len(vus)}")
    
    if hc:
        out_path = f'{BASE}/data/processed/clinvar_{gene}_highconf.csv'
        with open(out_path, 'w', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=list(hc[0].keys()))
            writer.writeheader()
            writer.writerows(hc)
        all_hc.extend(hc)

print(f"\nTotal HC definitive: {len(all_hc)}")
print(f"Genes with data: {[g for g in HRD_GENES if gene_variants[g]]}")
