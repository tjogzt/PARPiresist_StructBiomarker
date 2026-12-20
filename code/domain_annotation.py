# BRCA1/BRCA2 Domain Annotations
# Source: UniProt (P38398, P51587) + published structural studies
#
# BRCA1 domains:
#   RING finger: aa 24-65 (BARD1 interaction, E3 ligase)
#   BRCT1: aa 1646-1736 (phospho-peptide binding)
#   BRCT2: aa 1760-1855 (phospho-peptide binding)
#   Coiled-coil: aa 1395-1424 (PALB2 interaction)
#   NLS: aa 503-508, 606-615
#
# BRCA2 domains:
#   BRC1: aa 1002-1036
#   BRC2: aa 1212-1246
#   BRC3: aa 1424-1458
#   BRC4: aa 1521-1555
#   BRC5: aa 1666-1700
#   BRC6: aa 1830-1864
#   BRC7: aa 1971-2005
#   BRC8: aa 2050-2084
#   OB1: aa 2670-2800 (ssDNA binding)
#   OB2: aa 2801-2930 (ssDNA binding)
#   OB3: aa 2931-3069 (ssDNA binding)
#   Tower domain: aa 2700-2800
#   NLS: aa 3206-3229

BRCA1_DOMAINS = {
    "RING":       (24, 65),
    "BRCT1":      (1646, 1736),
    "BRCT2":      (1760, 1855),
    "Coiled-coil": (1395, 1424),
}

BRCA2_DOMAINS = {
    "BRC1":  (1002, 1036),
    "BRC2":  (1212, 1246),
    "BRC3":  (1424, 1458),
    "BRC4":  (1521, 1555),
    "BRC5":  (1666, 1700),
    "BRC6":  (1830, 1864),
    "BRC7":  (1971, 2005),
    "BRC8":  (2050, 2084),
    "OB1":   (2670, 2800),
    "OB2":   (2801, 2930),
    "OB3":   (2931, 3069),
}

# Domain importance scores (as used in manuscript)
# DBD (DNA-binding OB folds): 3
# RING: 2
# BRCT, BRC: 1
# Coiled-coil: 1
# Other/unstructured: 0

def get_domain(gene, pos):
    """Return (domain_name, importance_score) for a given gene and amino acid position."""
    if gene == "BRCA1":
        for name, (start, end) in BRCA1_DOMAINS.items():
            if start <= pos <= end:
                if name == "RING":
                    return name, 2
                elif "BRCT" in name:
                    return name, 1
                elif "Coiled-coil" in name:
                    return name, 1
        return "Other", 0
    elif gene == "BRCA2":
        for name, (start, end) in BRCA2_DOMAINS.items():
            if start <= pos <= end:
                if "BRC" in name:
                    return name, 1
                elif "OB" in name:
                    return "DBD", 3  # DNA-binding domain
        return "Other", 0
    return "Unknown", 0

def is_functional_domain(gene, pos):
    name, _ = get_domain(gene, pos)
    return 1 if name != "Other" else 0

# PPI Interface residues (from published structures)
# BRCA1-BARD1: RING domain interface (PDB 1JM7)
BRCA1_BARD1_INTERFACE = set(range(24, 66))  # RING domain, closed interval 24-65 (inclusive)

# BRCA2-DSS1 (SEM1) interface: UniProt P51587 "Interaction with SEM1" domain = aa 2481-2832
# (SEM1 is the HUGO name for DSS1). This spans the BRCA2 DBD helical/OB region bound by DSS1.
BRCA2_DSS1_INTERFACE = set(range(2481, 2833))

# BRCA2-RAD51: BRC repeats (PDB 1N0W)
BRCA2_RAD51_INTERFACE = set()
for start, end in [(1002,1036),(1212,1246),(1424,1458),(1521,1555),
                    (1666,1700),(1830,1864),(1971,2005),(2050,2084)]:
    BRCA2_RAD51_INTERFACE.update(range(start, end+1))

def is_ppi_interface(gene, pos):
    """Check if position is at a known protein-protein interface."""
    if gene == "BRCA1":
        if pos in BRCA1_BARD1_INTERFACE:
            return 1, "BARD1"
    elif gene == "BRCA2":
        if pos in BRCA2_DSS1_INTERFACE:
            return 1, "DSS1"
        if pos in BRCA2_RAD51_INTERFACE:
            return 1, "RAD51"
    return 0, "None"

if __name__ == "__main__":
    # Test
    tests = [("BRCA1", 30), ("BRCA1", 1700), ("BRCA1", 500),
             ("BRCA2", 1020), ("BRCA2", 2750), ("BRCA2", 900)]
    for gene, pos in tests:
        dom, imp = get_domain(gene, pos)
        is_ppi, partner = is_ppi_interface(gene, pos)
        print(f"{gene} pos={pos}: domain={dom}(imp={imp}), PPI={is_ppi}({partner})")
