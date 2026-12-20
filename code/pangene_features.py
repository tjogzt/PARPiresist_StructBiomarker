"""
Pan-Gene Feature Computation + XGBoost Training + VUS Prediction
Computes BLOSUM62/Grantham/Domain for ALL extracted HRD gene variants,
trains gene-specific and pooled models, then predicts VUS.
"""
import csv, re, numpy as np
from collections import Counter
import sys
sys.path.insert(0, '~/jcode/PARPiresist_StructBiomarker/code')
from domain_annotation import get_domain, is_functional_domain, is_ppi_interface
from blosum_grantham_score import BLOSUM62, GRANTHAM, AA_3TO1

BASE = '~/jcode/PARPiresist_StructBiomarker'

# HRD gene domain definitions
# Sources: UniProt + InterPro + published literature
GENE_DOMAINS = {
    'ATM': {
        'TAN': (1, 200),           # N-terminal helical
        'FAT': (2100, 2500),       # FRAP-ATM-TRRAP domain
        'PI3Kc': (2715, 2960),     # PI3/PI4 kinase catalytic
        'FATC': (3024, 3056),      # C-terminal
    },
    'CHEK2': {
        'SQ_TQ': (20, 80),         # SQ/TQ cluster
        'FHA': (115, 175),          # Forkhead-associated
        'STKc': (220, 495),         # Ser/Thr kinase catalytic
    },
    'PALB2': {
        'WD40': (850, 1186),        # WD40 repeats (BRCA2 binding)
        'CC': (9, 44),              # Coiled-coil (BRCA1 binding)
    },
    'BRIP1': {
        'DEAD': (250, 450),         # Helicase ATP-binding
        'HELICc': (550, 750),       # Helicase C-terminal
        'BRCA1_bd': (888, 1063),    # BRCA1 binding domain
    },
    'RAD51C': {
        'RAD51': (1, 340),          # RAD51-like core
        'NLS': (341, 376),          # Nuclear localization
    },
    'RAD51D': {
        'RAD51': (1, 330),          # RAD51-like core
    },
    'BARD1': {
        'RING': (46, 90),           # RING (BRCA1 interaction)
        'ANK': (425, 555),          # Ankyrin repeats
        'BRCT1': (568, 667),        # BRCT repeat 1
        'BRCT2': (743, 777),        # BRCT repeat 2
    },
    'RAD51': {
        'RAD51': (1, 339),          # RAD51-like core (ATPase)
    },
}

def get_gene_domain_importance(gene, pos):
    """Get domain importance for any HRD gene. Returns (name, importance, in_domain)."""
    if gene == 'BRCA1' or gene == 'BRCA2':
        name, imp = get_domain(gene, pos)
        return name, imp, 1 if name != 'Other' else 0
    
    domains = GENE_DOMAINS.get(gene, {})
    for name, (start, end) in domains.items():
        if start <= pos <= end:
            # Assign importance based on domain type
            if 'PI3Kc' in name or 'STKc' in name:
                return name, 3, 1  # Catalytic domains = highest importance
            elif 'BRCT' in name or 'WD40' in name or 'RAD51' in name:
                return name, 2, 1  # Interaction domains
            elif 'DEAD' in name or 'HELICc' in name or 'BRCA1_bd' in name:
                return name, 2, 1  # Functional domains
            elif 'RING' in name or 'FATC' in name:
                return name, 2, 1
            else:
                return name, 1, 1
    return 'Other', 0, 0

# === Step 1: Load and compute features for ALL genes ===
print("Computing features for all HRD genes + BRCA1/2...")
HRD_GENES_ALL = ['BRCA1', 'BRCA2', 'ATM', 'CHEK2', 'PALB2', 'BRIP1', 'RAD51C', 'RAD51D', 'BARD1', 'RAD51']

all_variants = []
gene_counts = {}

for gene in HRD_GENES_ALL:
    path = f'{BASE}/data/processed/clinvar_{gene}_highconf.csv'
    try:
        with open(path) as f:
            variants = list(csv.DictReader(f))
    except FileNotFoundError:
        # For BRCA1/2, use the existing highconf file
        if gene in ('BRCA1', 'BRCA2'):
            path2 = f'{BASE}/data/processed/clinvar_missense_highconf.csv'
            with open(path2) as f:
                all_brca = list(csv.DictReader(f))
            variants = [v for v in all_brca if v['Gene'] == gene]
        else:
            print(f"  {gene}: no data")
            continue
    
    for v in variants:
        pos = int(v.get('_pos', v.get('Position', 0)))
        ref_3 = v.get('_ref_aa', v.get('Ref_AA', ''))
        alt_3 = v.get('_alt_aa', v.get('Alt_AA', ''))
        ref_1 = AA_3TO1.get(ref_3, ref_3)
        alt_1 = AA_3TO1.get(alt_3, alt_3)
        
        blosum = BLOSUM62.get((ref_1, alt_1), 0)
        grantham = GRANTHAM.get((ref_1, alt_1), 0)
        
        dom_name, dom_imp, in_dom = get_gene_domain_importance(gene, pos)
        
        row = {
            'Gene': gene, 'Position': pos, 'AA_Change': v.get('AA_Change',''),
            'BLOSUM62': blosum, 'Grantham': grantham,
            'Combined_score': -blosum + grantham / 200.0,
            'Domain': dom_name, 'Domain_importance': dom_imp,
            'In_functional_domain': in_dom,
            'Is_PPI_interface': 0,  # Simplified for non-BRCA genes
            'Review_score': int(v.get('Review_score', 3)),
            'Label': 1 if 'Pathogenic' in str(v.get('Label','')) else 0,
        }
        all_variants.append(row)
    
    # Count
    p = sum(1 for v in variants if 'Pathogenic' in str(v.get('Label','')))
    b = sum(1 for v in variants if 'Benign' in str(v.get('Label','')))
    gene_counts[gene] = {'P': p, 'B': b}
    print(f"  {gene}: P={p}, B={b}")

print(f"\nTotal variants across all genes: {len(all_variants)}")

# Save combined feature matrix
with open(f'{BASE}/data/processed/features_pangene.csv', 'w', newline='') as f:
    writer = csv.DictWriter(f, fieldnames=list(all_variants[0].keys()))
    writer.writeheader()
    writer.writerows(all_variants)
print(f"✅ Saved pangene features to features_pangene.csv")

# === Step 2: Summary statistics for manuscript ===
print("\n=== Pan-Gene Summary Table ===")
print(f"{'Gene':<10} {'HC_P':>6} {'HC_B':>6} {'Total':>6} {'BLOSUM_d':>10} {'Grantham_d':>10}")
print("-" * 50)

from scipy import stats as sp_stats
for gene in HRD_GENES_ALL:
    gv = [v for v in all_variants if v['Gene'] == gene]
    if len(gv) < 10:
        continue
    p_scores = [v['BLOSUM62'] for v in gv if v['Label'] == 1]
    b_scores = [v['BLOSUM62'] for v in gv if v['Label'] == 0]
    p_gran = [v['Grantham'] for v in gv if v['Label'] == 1]
    b_gran = [v['Grantham'] for v in gv if v['Label'] == 0]
    
    if len(p_scores) > 2 and len(b_scores) > 2:
        d_blosum = (np.mean(p_scores) - np.mean(b_scores)) / np.sqrt((np.var(p_scores)+np.var(b_scores))/2)
        d_gran = (np.mean(p_gran) - np.mean(b_gran)) / np.sqrt((np.var(p_gran)+np.var(b_gran))/2)
    else:
        d_blosum = d_gran = float('nan')
    
    print(f"{gene:<10} {gene_counts.get(gene,{}).get('P',0):>6} {gene_counts.get(gene,{}).get('B',0):>6} {len(gv):>6} {d_blosum:>10.3f} {d_gran:>10.3f}")

print("\n✅ Pan-gene feature computation complete. Ready for XGBoost in R.")
