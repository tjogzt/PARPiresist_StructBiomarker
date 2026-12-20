#!/usr/bin/env python3
"""
下载BRCA相关PDB结构
"""

import os
import urllib.request
from pathlib import Path

# Create directories
pdb_dir = Path("structural_biomarker/pdb_files")
pdb_dir.mkdir(parents=True, exist_ok=True)

# BRCA-related PDB structures
pdb_list = [
    # BRCA1 structures
    ("1JNX", "BRCA1 BRCT domain (1646-1859)"),
    ("1T15", "BRCA1 BRCT domain"),
    ("1JM7", "BRCA1 RING domain (1-112)"),
    
    # BRCA2 structures
    ("1MIU", "BRCA2 BRC repeat"),
    ("1PZN", "BRCA2 DNA-binding domain"),
    ("3EU7", "BRCA2 BRC repeats with RAD51"),
    
    # PARP1 structures (for drug-binding studies)
    ("4DQY", "PARP1 catalytic domain"),
    ("5DS3", "PARP1 with olaparib"),
]

def download_pdb(pdb_id, description):
    """下载PDB文件"""
    url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
    output_file = pdb_dir / f"{pdb_id}.pdb"
    
    if output_file.exists():
        print(f"✓ {pdb_id} already exists: {description}")
        return True
    
    try:
        print(f"Downloading {pdb_id}: {description}...")
        urllib.request.urlretrieve(url, output_file)
        print(f"  ✓ Saved to {output_file}")
        return True
    except Exception as e:
        print(f"  ✗ Failed to download {pdb_id}: {e}")
        return False

print("=" * 60)
print("Downloading BRCA and PARP PDB Structures")
print("=" * 60)
print()

success_count = 0
for pdb_id, description in pdb_list:
    if download_pdb(pdb_id, description):
        success_count += 1
    print()

print("=" * 60)
print(f"Download complete: {success_count}/{len(pdb_list)} structures")
print(f"Saved to: {pdb_dir.absolute()}")
print("=" * 60)

# Create the structure information file
info_file = pdb_dir / "structure_info.txt"
with open(info_file, "w") as f:
    f.write("# BRCA and PARP PDB Structures for Molecular Dynamics\n\n")
    for pdb_id, description in pdb_list:
        f.write(f"{pdb_id}: {description}\n")
        pdb_file = pdb_dir / f"{pdb_id}.pdb"
        if pdb_file.exists():
            f.write(f"  Status: Downloaded\n")
            f.write(f"  File: {pdb_file.name}\n")
        else:
            f.write(f"  Status: Not downloaded\n")
        f.write("\n")

print(f"\nStructure info saved to: {info_file}")
