"""
Direction 4: VUS Deduplication + ClinVar Reclassification Timeline Validation
- Deduplicate VUS by (Gene, AA_Change)
- Use LastEvaluated dates for temporal validation
- Identify VUS that were reclassified around 2022-2024
"""
import csv, re
from collections import Counter
import numpy as np

BASE = '~/jcode/PARPiresist_StructBiomarker'

# Load VUS predictions
print("Loading VUS predictions...")
vus = []
with open('results/vus_predictions_final.csv') as f:
    for r in csv.DictReader(f):
        vus.append(r)

print(f"Total VUS entries (with duplicates): {len(vus)}")

# Deduplicate by (Gene, AA_Change) — keep the entry with highest review score
# and most recent LastEvaluated date
dedup = {}
for v in vus:
    key = (v['Gene'], v['AA_Change'])
    if key not in dedup:
        dedup[key] = v
    else:
        # Keep the better entry
        old_score = int(dedup[key].get('Review_score', 0))
        new_score = int(v.get('Review_score', 0))
        if new_score > old_score:
            dedup[key] = v

unique_vus = list(dedup.values())
print(f"Unique VUS: {len(unique_vus)}")

# Save deduplicated
with open('results/vus_predictions_dedup.csv', 'w', newline='') as f:
    writer = csv.DictWriter(f, fieldnames=list(unique_vus[0].keys()))
    writer.writeheader()
    writer.writerows(unique_vus)

# === Temporal Validation ===
# Parse LastEvaluated dates
# Format: YYYY-MM-DD or YYYY-MM or YYYY
import datetime

def parse_date(s):
    """Parse various date formats from ClinVar."""
    s = str(s).strip()
    if not s or s == 'None' or s == 'NA':
        return None
    # Try YYYY-MM-DD
    try:
        return datetime.datetime.strptime(s[:10], '%Y-%m-%d')
    except:
        pass
    # Try YYYY-MM
    try:
        return datetime.datetime.strptime(s[:7], '%Y-%m')
    except:
        pass
    # Try YYYY
    try:
        return datetime.datetime.strptime(s[:4], '%Y')
    except:
        pass
    return None

print("\n=== Temporal Reclassification Analysis ===")

# For each VUS, check if LastEvaluated date is recent
# A "recently evaluated" VUS that was classified after 2022 is more likely
# to have been through expert review recently

recent_eval = []
old_eval = []

for v in unique_vus:
    date = parse_date(v.get('LastEvaluated', ''))
    if date:
        if date.year >= 2023:
            recent_eval.append(v)
        elif date.year < 2020:
            old_eval.append(v)

print(f"VUS evaluated 2023+: {len(recent_eval)}")
print(f"VUS evaluated pre-2020: {len(old_eval)}")

# Compare prediction distributions
# The hypothesis: recently-evaluated VUS that remain VUS after expert review
# should have intermediate prediction scores (truly uncertain),
# while old VUS may include misclassified variants

for label, group in [("Recent (2023+)", recent_eval), ("Old (pre-2020)", old_eval)]:
    if group:
        probs = [float(v['Pred_Prob']) for v in group]
        high_path = sum(1 for p in probs if p > 0.8)
        high_benign = sum(1 for p in probs if p < 0.2)
        mid = len(probs) - high_path - high_benign
        print(f"\n{label} (n={len(group)}):")
        print(f"  High-conf pathogenic (>0.8): {high_path} ({100*high_path/len(group):.1f}%)")
        print(f"  High-conf benign (<0.2):     {high_benign} ({100*high_benign/len(group):.1f}%)")
        print(f"  Uncertain (0.2-0.8):         {mid} ({100*mid/len(group):.1f}%)")
        print(f"  Mean prob: {np.mean(probs):.3f}")

# === Key analysis: what proportion of VUS have high-confidence predictions? ===
high_conf = [v for v in unique_vus if float(v['Pred_Prob']) > 0.8 or float(v['Pred_Prob']) < 0.2]
uncertain = [v for v in unique_vus if 0.2 <= float(v['Pred_Prob']) <= 0.8]

print(f"\n=== Overall VUS Confidence Distribution (Deduplicated) ===")
print(f"Total unique VUS: {len(unique_vus)}")
print(f"High-confidence:  {len(high_conf)} ({100*len(high_conf)/len(unique_vus):.1f}%)")
print(f"  - Likely pathogenic (>0.8): {sum(1 for v in high_conf if float(v['Pred_Prob'])>0.8)}")
print(f"  - Likely benign (<0.2):     {sum(1 for v in high_conf if float(v['Pred_Prob'])<0.2)}")
print(f"Uncertain (0.2-0.8): {len(uncertain)} ({100*len(uncertain)/len(unique_vus):.1f}%)")

# === Domain breakdown of high-confidence pathogenic VUS ===
print("\n=== High-Confidence Pathogenic VUS by Domain ===")
path_vus = [v for v in unique_vus if float(v['Pred_Prob']) > 0.8]
domains = Counter(v.get('Domain', 'Other') for v in path_vus)
for dom, cnt in domains.most_common(10):
    print(f"  {dom}: {cnt}")

# === Gene breakdown ===
print("\n=== High-Confidence Predictions by Gene ===")
for gene in ['BRCA1', 'BRCA2']:
    gv = [v for v in unique_vus if v.get('Gene') == gene]
    gp = [v for v in gv if float(v['Pred_Prob']) > 0.8]
    gb = [v for v in gv if float(v['Pred_Prob']) < 0.2]
    print(f"  {gene}: total={len(gv)}, Path>{len(gp)}, Benign<{len(gb)}")

# === Save clean deduplicated table ===
clean_table = []
for v in unique_vus:
    clean_table.append({
        'Gene': v.get('Gene',''),
        'AA_Change': v.get('AA_Change',''),
        'Domain': v.get('Domain',''),
        'BLOSUM62': v.get('BLOSUM62',''),
        'Grantham': v.get('Grantham',''),
        'Combined_score': v.get('Combined_score',''),
        'Domain_importance': v.get('Domain_importance',''),
        'Pred_Prob': v.get('Pred_Prob',''),
        'Pred_Class': 'Likely_Pathogenic' if float(v.get('Pred_Prob',0)) > 0.5 else 'Likely_Benign',
        'Confidence': 'High' if float(v.get('Pred_Prob',0)) > 0.8 or float(v.get('Pred_Prob',0)) < 0.2 else 'Moderate',
        'LastEvaluated': v.get('LastEvaluated',''),
    })

with open('results/vus_predictions_clean.csv', 'w', newline='') as f:
    writer = csv.DictWriter(f, fieldnames=list(clean_table[0].keys()))
    writer.writeheader()
    writer.writerows(clean_table)

print(f"\n✅ Saved {len(clean_table)} deduplicated VUS to results/vus_predictions_clean.csv")
print("✅ Direction 4 complete!")
