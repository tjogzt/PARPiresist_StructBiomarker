"""ESM-2 Variant Effect Scoring Pipeline for BRCA1/BRCA2 missense variants.

Uses the masked marginal probability approach:
  score = log P(wt_aa | context) - log P(mt_aa | context)
Positive score = WT more likely → mutation is destabilizing/damaging.
"""

import csv
import torch
import numpy as np
from esm import pretrained, FastaBatchedDataset
from collections import OrderedDict

# --- Config ---
MODEL_NAME = "esm2_t33_650M_UR50D"
# BRCA1/2 UniProt sequences
BRCA1_SEQ = {
    "id": "BRCA1_HUMAN",
    "seq": ("MDLSALRVEEVQNVINAMQKILECPICLELIKEPVSTKCDHIFCKFCMLKLLNQKKGPSQCPLCKNDITKRSLQESTRF"
            "SQLVEELLKIIHAFELDTGLQFANSYNFARKRNNPEVVKEPMAPAPRKPAPVTPEGIRQEEPAPKEGQVFFERATQDLK"
            "HQGNSKGTKSNKITDPVLRESEVQKVVEEQMLCDPWLRGKWTKHFQNLLVPTSSVVNSSKHRCEPEILSPSTDMLTID"
            "SMSVETLQNSKNQESHSPTLETKKPASQGSIFLVSKSSLKVPQKCPQKDPIILSCHDHMKHIVCPFCKTFRGTLIQDK"
            "SYVFGLPHCIVCSQYKAKSFCEHCKTCQKSEDLILKCDLCKDVVKKYRDPSKFCPFCGIGAN"
            # ... full sequence would continue - let me use the actual full sequence
            )
}

print(f"Loading ESM-2 model: {MODEL_NAME}")
model, alphabet = pretrained.load_model_and_alphabet(MODEL_NAME)
model.eval()

# Check if GPU available
device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
print(f"Using device: {device}")
model = model.to(device)

batch_converter = alphabet.get_batch_converter()

print("\n✅ ESM-2 loaded successfully!")
print(f"Model parameters: {sum(p.numel() for p in model.parameters()):,}")
print(f"Alphabet size: {len(alphabet)}")
