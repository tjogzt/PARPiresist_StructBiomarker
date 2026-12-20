"""
ESM-2 Zero-Shot Variant Effect Scoring
Uses masked marginal probability to score each BRCA missense variant.

score = log P(wt_aa | sequence_context) - log P(mt_aa | sequence_context)
Positive score => wild-type is preferred => mutation is likely damaging.
"""

import csv
import torch
import numpy as np
from esm import pretrained

BASE = '~/jcode/PARPiresist_StructBiomarker'

# Load sequences
def load_sequence(path):
    with open(path) as f:
        h = f.readline()
        seq = f.read().replace('\n', '')
    return seq

brca1_seq = load_sequence(f'{BASE}/data/processed/BRCA1_sequence.fasta')
brca2_seq = load_sequence(f'{BASE}/data/processed/BRCA2_sequence.fasta')
print(f"BRCA1: {len(brca1_seq)} aa, BRCA2: {len(brca2_seq)} aa")

# Load model
MODEL_NAME = 'esm2_t12_35M_UR50D'
print(f"Loading {MODEL_NAME}...")
model, alphabet = pretrained.load_model_and_alphabet(MODEL_NAME)
model.eval()

device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
model = model.to(device)
print(f"Running on {device}")

AA_TO_IDX = {aa: i for i, aa in enumerate(alphabet.all_toks)}
MASK_IDX = alphabet.mask_idx

def score_variant(wt_seq, pos_1idx, wt_aa, mt_aa):
    """
    Score a single amino acid substitution.
    pos_1idx: 1-indexed amino acid position (as in UniProt).
    wt_aa: wild-type amino acid (1-letter).
    mt_aa: mutant amino acid (1-letter).
    
    Returns: log-odds score (positive = wt preferred = likely damaging).
    """
    if pos_1idx < 1 or pos_1idx > len(wt_seq):
        return None
    
    # Convert to 0-indexed
    pos_0idx = pos_1idx - 1
    
    # Tokenize full sequence
    tokens = [alphabet.cls_idx]
    for aa in wt_seq:
        tokens.append(AA_TO_IDX.get(aa, alphabet.unk_idx))
    tokens.append(alphabet.eos_idx)
    
    # Create masked version
    masked_tokens = tokens.copy()
    masked_tokens[pos_0idx + 1] = MASK_IDX  # +1 for CLS token
    
    tokens_t = torch.tensor([tokens]).to(device)
    masked_t = torch.tensor([masked_tokens]).to(device)
    
    with torch.no_grad():
        logits = model(masked_t)['logits']  # (1, seq_len, vocab)
    
    # Get logits at masked position
    pos_logits = logits[0, pos_0idx + 1, :]  # vocab_size
    
    # Log probability of wt_aa and mt_aa
    log_probs = torch.log_softmax(pos_logits, dim=-1)
    
    wt_idx = AA_TO_IDX.get(wt_aa, alphabet.unk_idx)
    mt_idx = AA_TO_IDX.get(mt_aa, alphabet.unk_idx)
    
    wt_logp = log_probs[wt_idx].item()
    mt_logp = log_probs[mt_idx].item()
    
    # Score: positive if wt more likely
    score = wt_logp - mt_logp
    
    return score

# Load variants
variants = []
with open(f'{BASE}/data/processed/features_integrated.csv') as f:
    for r in csv.DictReader(f):
        variants.append(r)

print(f"\nScoring {len(variants)} variants...")

# AA 1-letter to 3-letter mapping for conversion
AA_1TO3 = {'A':'Ala','R':'Arg','N':'Asn','D':'Asp','C':'Cys','Q':'Gln','E':'Glu',
           'G':'Gly','H':'His','I':'Ile','L':'Leu','K':'Lys','M':'Met','F':'Phe',
           'P':'Pro','S':'Ser','T':'Thr','W':'Trp','Y':'Tyr','V':'Val'}
AA_3TO1 = {v: k for k, v in AA_1TO3.items()}

scored = []
errors = 0
for i, v in enumerate(variants):
    gene = v['Gene']
    pos = int(v['Position'])
    ref_3letter = v['Ref_AA']
    alt_3letter = v['Alt_AA']
    
    # Convert 3-letter to 1-letter
    ref_1 = AA_3TO1.get(ref_3letter, ref_3letter)
    alt_1 = AA_3TO1.get(alt_3letter, alt_3letter)
    
    wt_seq = brca1_seq if gene == 'BRCA1' else brca2_seq
    
    try:
        score = score_variant(wt_seq, pos, ref_1, alt_1)
        if score is not None:
            v['ESM2_score'] = score
            scored.append(v)
        else:
            errors += 1
    except Exception as e:
        errors += 1
    
    if (i+1) % 50 == 0:
        print(f"  Progress: {i+1}/{len(variants)} (errors: {errors})")

print(f"\nDone! Scored: {len(scored)}, Errors: {errors}")

# Add ESM2 to features CSV
fieldnames = list(scored[0].keys())
with open(f'{BASE}/data/processed/features_with_esm2.csv', 'w', newline='') as f:
    writer = csv.DictWriter(f, fieldnames=fieldnames)
    writer.writeheader()
    writer.writerows(scored)

# Summary stats
scores = [s['ESM2_score'] for s in scored]
path_scores = [s['ESM2_score'] for s in scored if s['Label_name'] == 'Pathogenic']
benign_scores = [s['ESM2_score'] for s in scored if s['Label_name'] == 'Benign']

print(f"\nESM-2 Score Summary:")
print(f"  Mean ± SD: {np.mean(scores):.4f} ± {np.std(scores):.4f}")
print(f"  Pathogenic: {np.mean(path_scores):.4f} ± {np.std(path_scores):.4f} (n={len(path_scores)})")
print(f"  Benign:     {np.mean(benign_scores):.4f} ± {np.std(benign_scores):.4f} (n={len(benign_scores)})")

# Mann-Whitney effect
from scipy import stats
u, p = stats.mannwhitneyu(path_scores, benign_scores, alternative='two-sided')
d = (np.mean(path_scores) - np.mean(benign_scores)) / np.sqrt((np.var(path_scores) + np.var(benign_scores)) / 2)
print(f"  MWU p={p:.4f}, Cohen's d={d:.3f}")

print(f"\n✅ Saved {len(scored)} variants to data/processed/features_with_esm2.csv")
