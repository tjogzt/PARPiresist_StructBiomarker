#!/usr/bin/env python3
"""
短期任务：PyMOL结构可视化
生成关键突变位点的高质量结构图
"""

import subprocess
import os
from pathlib import Path

# Create the output directory
vis_dir = Path("structural_biomarker/visualizations")
vis_dir.mkdir(parents=True, exist_ok=True)

print("=" * 60)
print("PyMOL Structural Visualization")
print("=" * 60)
print()

# =============================================================================
# Part 1: Generate PyMOL scripts for each PDB
# =============================================================================

print("Part 1: Generating PyMOL scripts...")

# BRCA1 RING domain (1JM7)
ring_script = f"""
# BRCA1 RING Domain Visualization
load structural_biomarker/pdb_files/1JM7.pdb

# Set display
hide everything, all
show cartoon, all
color gray80, all

# Highlight functional regions
select zinc_site, resn CYS or resn HIS
color yellow, zinc_site
show sticks, zinc_site

# Domain regions (RING: 1-110)
select ring_domain, resi 1-110
color skyblue, ring_domain

# Add annotations
set ray_opaque_background, off
bg_color white

# Set view
rotate y, 45
rotate x, -20
zoom complete=1

# Save images
png {vis_dir}/BRCA1_RING_domain.png, 1200, 1200, dpi=300
png {vis_dir}/BRCA1_RING_domain_ray.png, 1200, 1200, dpi=300, ray=1

# Save session
save {vis_dir}/BRCA1_RING_session.pse

quit
"""

# BRCA2 DNA-binding domain (1PZN)
dbd_script = f"""
# BRCA2 DNA-Binding Domain Visualization
load structural_biomarker/pdb_files/1PZN.pdb

hide everything, all
show cartoon, all
color gray70, all

# DNA-binding domain regions
select helical, ss h
color salmon, helical

select beta_sheet, ss s
color lightblue, beta_sheet

# Highlight important residues for DNA binding
select dna_binding, (resi 2450-2700) within 5 of (not protein)
color red, dna_binding
show sticks, dna_binding

bg_color white
rotate y, 60
zoom complete=1

png {vis_dir}/BRCA2_DBD_domain.png, 1200, 1200, dpi=300
png {vis_dir}/BRCA2_DBD_domain_ray.png, 1200, 1200, dpi=300, ray=1

save {vis_dir}/BRCA2_DBD_session.pse

quit
"""

# PARP1 catalytic domain (4DQY)
parp_script = f"""
# PARP1 Catalytic Domain Visualization
load structural_biomarker/pdb_files/4DQY.pdb

hide everything, all
show cartoon, all
color lightgray, all

# Catalytic domain
select active_site, resi 859-908
color orange, active_site

# NAD binding site
select nad_site, (within 8 of (resi 859-908))
color cyan, nad_site

bg_color white
rotate y, 45
zoom complete=1

png {vis_dir}/PARP1_catalytic_domain.png, 1200, 1200, dpi=300
png {vis_dir}/PARP1_catalytic_domain_ray.png, 1200, 1200, dpi=300, ray=1

save {vis_dir}/PARP1_catalytic_session.pse

quit
"""

# PARP1 + Olaparib complex (5DS3)
parp_drug_script = f"""
# PARP1-Olaparib Complex Visualization
load structural_biomarker/pdb_files/5DS3.pdb

hide everything, all
show cartoon, chain A
color lightgray, chain A

# Show olaparib (if present as ligand)
select ligand, not polymer
color green, ligand
show sticks, ligand

# Binding site
select binding_site, (chain A within 4 of ligand)
color cyan, binding_site
show sticks, binding_site

bg_color white
rotate y, 45
zoom ligand, complete=2

png {vis_dir}/PARP1_Olaparib_complex.png, 1200, 1200, dpi=300
png {vis_dir}/PARP1_Olaparib_complex_ray.png, 1200, 1200, dpi=300, ray=1

save {vis_dir}/PARP1_Olaparib_session.pse

quit
"""

# Write script files
scripts = {
    'BRCA1_RING': ring_script,
    'BRCA2_DBD': dbd_script,
    'PARP1_catalytic': parp_script,
    'PARP1_Olaparib': parp_drug_script
}

for name, script in scripts.items():
    script_file = Path(f"structural_biomarker/pymol_scripts/{name}_visualize.pml")
    script_file.parent.mkdir(parents=True, exist_ok=True)
    with open(script_file, 'w') as f:
        f.write(script)
    print(f"  ✓ {name}")

print()

# =============================================================================
# Part 2: Batch-run PyMOL (if available)
# =============================================================================

print("Part 2: Running PyMOL visualizations...")

# Check whether PyMOL is available
pymol_available = False
try:
    result = subprocess.run(['pymol', '-c'], capture_output=True, timeout=5)
    pymol_available = True
    print("  ✓ PyMOL found")
except:
    print("  ⚠ PyMOL not found in PATH, will generate scripts only")

if pymol_available:
    print("\n  Generating structure images...")
    for name in scripts.keys():
        script_file = f"structural_biomarker/pymol_scripts/{name}_visualize.pml"
        print(f"    Processing {name}...")
        try:
            subprocess.run(['pymol', '-cq', script_file], 
                          capture_output=True, timeout=60)
            print(f"    ✓ {name} completed")
        except Exception as e:
            print(f"    ✗ {name} failed: {e}")
else:
    print("\n  Using alternative method: PyMOL scripts generated")
    print("  You can run these manually in PyMOL GUI or batch mode")
    print("  Scripts location: structural_biomarker/pymol_scripts/")

# =============================================================================
# Part 3: Generate domain annotation files
# =============================================================================

print("\nPart 3: Generating domain annotation files...")

domain_annotations = {
    'BRCA1': {
        'domains': [
            {'name': 'RING', 'start': 1, 'end': 110, 
             'function': 'E3 ubiquitin ligase activity',
             'key_residues': [24, 27, 39, 41, 44, 45, 61, 64, 66, 71, 78, 81, 84, 86]},
            {'name': 'Coiled-coil', 'start': 1364, 'end': 1437,
             'function': 'Protein-protein interaction'},
            {'name': 'BRCT1', 'start': 1642, 'end': 1736,
             'function': 'DNA damage recognition',
             'key_residues': [1655, 1657, 1700, 1702, 1705, 1766]},
            {'name': 'BRCT2', 'start': 1760, 'end': 1855,
             'function': 'DNA damage recognition'}
        ]
    },
    'BRCA2': {
        'domains': [
            {'name': 'BRC repeats', 'start': 1000, 'end': 2200,
             'function': 'RAD51 interaction',
             'hotspot_mutations': [2034, 2064, 2096]},
            {'name': 'DNA-binding domain', 'start': 2450, 'end': 2700,
             'function': 'Homologous recombination'},
            {'name': 'Tower domain', 'start': 2800, 'end': 3000,
             'function': 'DNA binding'},
            {'name': 'OB folds', 'start': 2650, 'end': 2950,
             'function': 'DNA binding'}
        ]
    }
}

# Save as CSV (for mutation mapping)
domain_rows = []
for gene, data in domain_annotations.items():
    for domain in data['domains']:
        key_res_str = ','.join(map(str, domain.get('key_residues', []))) if 'key_residues' in domain else ''
        domain_rows.append({
            'Gene': gene,
            'Domain': domain['name'],
            'Start': domain['start'],
            'End': domain['end'],
            'Function': domain['function'],
            'Key_Residues': key_res_str
        })

import csv
domain_csv = vis_dir / "domain_annotations.csv"
with open(domain_csv, 'w', newline='') as f:
    writer = csv.DictWriter(f, fieldnames=['Gene', 'Domain', 'Start', 'End', 'Function', 'Key_Residues'])
    writer.writeheader()
    writer.writerows(domain_rows)

print(f"  ✓ Domain annotations saved to: {domain_csv}")

# =============================================================================
# Part 4: Key mutation site list (for PyMOL annotation)
# =============================================================================

print("\nPart 4: Preparing key mutation sites for visualization...")

# Read the predicted stability data
import pandas as pd
stability_file = "structural_biomarker/stability_predictions/mutation_stability_predictions.csv"
if os.path.exists(stability_file):
    stability_df = pd.read_csv(stability_file)
    
    # Select the mutations with the highest ΔΔG (most destabilizing)
    top_destab = stability_df.nsmallest(20, 'DDG') if 'DDG' in stability_df.columns else stability_df.head(20)
    
    # Format by gene and position
    mutations_viz = []
    for idx, row in top_destab.iterrows():
        gene = row['Gene']
        pos = row['Position']
        mutation = f"{row['Ref_AA']}{pos}{row['Mut_AA']}"
        ddg = row['DDG'] if 'DDG' in row else 'N/A'
        clinical = row['Original_Class'] if 'Original_Class' in row else ''
        
        mutations_viz.append({
            'Gene': gene,
            'Mutation': mutation,
            'Position': pos,
            'DDG': ddg,
            'Clinical_Class': clinical
        })
    
    mut_csv = vis_dir / "key_mutations_for_visualization.csv"
    pd.DataFrame(mutations_viz).to_csv(mut_csv, index=False)
    print(f"  ✓ Key mutations saved to: {mut_csv}")
    
    # Generate the PyMOL annotation script
    for gene in ['BRCA1', 'BRCA2']:
        gene_muts = [m for m in mutations_viz if m['Gene'] == gene]
        if gene_muts:
            pml_content = f"# {gene} Key Mutations Annotation\n"
            pml_content += f"# Load the corresponding structure first\n\n"
            
            for mut in gene_muts[:10]:  # limit to top 10
                pos = mut['Position']
                pml_content += f"# Mutation: {mut['Mutation']} (ΔΔG={mut['DDG']}, {mut['Clinical_Class']})\n"
                pml_content += f"select mut_{pos}, resi {pos}\n"
                pml_content += f"color red, mut_{pos}\n"
                pml_content += f"show spheres, mut_{pos}\n\n"
            
            pml_file = vis_dir / f"{gene}_mutation_annotations.pml"
            with open(pml_file, 'w') as f:
                f.write(pml_content)
            print(f"  ✓ {gene} mutation annotation script: {pml_file}")

print()
print("=" * 60)
print("Structural Visualization Setup Complete")
print("=" * 60)
print()
print("Generated files:")
print(f"  • PyMOL scripts: structural_biomarker/pymol_scripts/")
print(f"  • Domain annotations: {vis_dir}/domain_annotations.csv")
print(f"  • Mutation visualization: {vis_dir}/*.csv")
print()
print("Next steps:")
print("  1. Run PyMOL scripts to generate images")
print("  2. Load mutation annotations into PyMOL")
print("  3. Export high-quality figures for paper")

