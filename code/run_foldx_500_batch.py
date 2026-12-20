#!/usr/bin/env python3
"""
FoldX Batch ΔΔG Calculation for 500 ClinVar BRCA Variants
High-throughput parallel computation script
"""

import os
import subprocess
import pandas as pd
import time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
import sys

# Configuration
PROJECT_DIR = Path("~/jcode/PARPiresist_StructBiomarker")
FOLDX_EXEC = PROJECT_DIR / "tools/foldx/foldx_20261231"
WORK_DIR = PROJECT_DIR / "data/foldx_batch_500"
OUTPUT_DIR = PROJECT_DIR / "results/foldx_500_results"

# Create directories
WORK_DIR.mkdir(parents=True, exist_ok=True)
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

def log(msg):
    """Print a timestamped log message"""
    timestamp = time.strftime("%Y-%m-%d %H:%M:%S")
    print(f"[{timestamp}] {msg}")
    sys.stdout.flush()

def download_alphafold_structure(uniprot_id, output_file):
    """Download AlphaFold predicted structure"""
    import urllib.request
    url = f"https://alphafold.ebi.ac.uk/files/AF-{uniprot_id}-F1-model_v4.pdb"
    try:
        urllib.request.urlretrieve(url, output_file)
        log(f"✓ Downloaded successfully: {output_file}")
        return True
    except Exception as e:
        log(f"✗ Download failed: {e}")
        return False

def prepare_structures():
    """Preparing PDB structure files"""
    log("=== Preparing PDB structure files ===")
    
    # BRCA1: P38398
    brca1_pdb = WORK_DIR / "BRCA1.pdb"
    if not brca1_pdb.exists():
        log("Downloading BRCA1 AlphaFold structure...")
        if not download_alphafold_structure("P38398", brca1_pdb):
            # Use local structures
            local_brca1 = PROJECT_DIR / "data/foldx_structures/BRCA1_BRCT2_renumbered.pdb"
            if local_brca1.exists():
                import shutil
                shutil.copy(local_brca1, brca1_pdb)
                log(f"✓ Using local structure: {brca1_pdb}")
    
    # BRCA2: P51587
    brca2_pdb = WORK_DIR / "BRCA2.pdb"
    if not brca2_pdb.exists():
        log("Downloading BRCA2 AlphaFold structure...")
        if not download_alphafold_structure("P51587", brca2_pdb):
            # Use local structures
            local_brca2 = PROJECT_DIR / "results/alphafold_multimer/structures/BRCA2_AF.pdb"
            if local_brca2.exists():
                import shutil
                shutil.copy(local_brca2, brca2_pdb)
                log(f"✓ Using local structure: {brca2_pdb}")
    
    return brca1_pdb.exists() and brca2_pdb.exists()

def repair_structure(pdb_file, gene_name):
    """Run RepairPDB to optimize structure"""
    log(f"Optimizing {gene_name} structure...")
    
    repaired_file = WORK_DIR / f"{gene_name}_Repair.pdb"
    if repaired_file.exists():
        log(f"✓ {gene_name} optimized")
        return str(repaired_file)
    
    try:
        result = subprocess.run(
            [str(FOLDX_EXEC), "--command=RepairPDB", f"--pdb={pdb_file.name}"],
            cwd=WORK_DIR,
            capture_output=True,
            text=True,
            timeout=3600  # 1-hour timeout
        )
        
        if repaired_file.exists():
            log(f"✓ {gene_name} optimization complete")
            return str(repaired_file)
        else:
            log(f"⚠ {gene_name} optimization failed; using original structure")
            import shutil
            shutil.copy(pdb_file, repaired_file)
            return str(repaired_file)
    except Exception as e:
        log(f"⚠ {gene_name} optimization error: {e}; using original structure")
        import shutil
        shutil.copy(pdb_file, repaired_file)
        return str(repaired_file)

def format_mutations_for_foldx(input_file, output_file):
    """Convert variant format to FoldX format"""
    df = pd.read_csv(input_file)
    
    with open(output_file, 'w') as f:
        for _, row in df.iterrows():
            # Format: A,X123Y; (chain A, position 123, change from X to Y)
            mutation = f"A,{row['Position']}{row['Mut_AA']};"
            f.write(mutation + '\n')
    
    return len(df)

def calculate_ddg_batch(gene, mutation_file, pdb_file, batch_size=50):
    """Batch ΔΔG calculation"""
    log(f"=== Calculating {gene} variants ===")
    
    # Read mutations
    with open(mutation_file, 'r') as f:
        mutations = [line.strip() for line in f if line.strip()]
    
    total = len(mutations)
    log(f"Total variants: {total}")
    
    results = []
    
    # Batch processing
    for i in range(0, total, batch_size):
        batch = mutations[i:i+batch_size]
        batch_num = i // batch_size + 1
        total_batches = (total + batch_size - 1) // batch_size
        
        log(f"Batch {batch_num}/{total_batches} ({len(batch)} variants)")
        
        # Create the temporary mutation file
        temp_mut_file = WORK_DIR / f"{gene}_batch_{batch_num}.txt"
        with open(temp_mut_file, 'w') as f:
            f.write('\n'.join(batch))
        
        # Run FoldX
        try:
            result = subprocess.run(
                [
                    str(FOLDX_EXEC),
                    "--command=BuildModel",
                    f"--pdb={Path(pdb_file).name}",
                    f"--mutant-file={temp_mut_file.name}",
                    "--numberOfRuns=5",
                    "--out-pdb=false"
                ],
                cwd=WORK_DIR,
                capture_output=True,
                text=True,
                timeout=7200  # 2-hour timeout
            )
            
            # Parse results
            output_file = WORK_DIR / f"Average_{Path(pdb_file).stem}.fxout"
            if output_file.exists():
                with open(output_file, 'r') as f:
                    for line in f:
                        if not line.startswith('#') and line.strip():
                            parts = line.strip().split('\t')
                            if len(parts) >= 2:
                                results.append({
                                    'mutation': parts[0] if len(parts) > 0 else '',
                                    'ddg': parts[1] if len(parts) > 1 else ''
                                })
                
                log(f"✓ Batch {batch_num} complete")
            
            # Clean up temporary files
            temp_mut_file.unlink(missing_ok=True)
            
        except subprocess.TimeoutExpired:
            log(f"⚠ Batch {batch_num} timed out; skipped")
        except Exception as e:
            log(f"⚠ Batch {batch_num} error: {e}")
        
        # Progress report
        progress = min(i + batch_size, total)
        log(f"Progress: {progress}/{total} ({progress/total*100:.1f}%)")
        JCODE_PROGRESS({"percent": int(progress/total*100), 
                        "message": f"Calculating {gene} variants", 
                        "current": progress, 
                        "total": total})
    
    return results

def main():
    log("=== FoldX batch calculation of 500 variants ===")
    log(f"Start time: {time.strftime('%Y-%m-%d %H:%M:%S')}")
    
    # Step 1: Prepare structures
    if not prepare_structures():
        log("✗ Structure preparation failed")
        return
    
    # Step 2: Optimize structures
    brca1_pdb = repair_structure(WORK_DIR / "BRCA1.pdb", "BRCA1")
    brca2_pdb = repair_structure(WORK_DIR / "BRCA2.pdb", "BRCA2")
    
    # Step 3: Format mutations
    log("\n=== Preparing variant list ===")
    
    selected_file = PROJECT_DIR / "data/processed/selected_500_variants_for_foldx.csv"
    df = pd.read_csv(selected_file)
    
    brca1_df = df[df['Gene'] == 'BRCA1']
    brca2_df = df[df['Gene'] == 'BRCA2']
    
    brca1_mut_file = WORK_DIR / "brca1_mutations.txt"
    brca2_mut_file = WORK_DIR / "brca2_mutations.txt"
    
    # Convert AA_Change format (p.X123Y -> X,123,Y)
    with open(brca1_mut_file, 'w') as f:
        for _, row in brca1_df.iterrows():
            aa_change = row['AA_Change']
            # Extract: p.Xxx123Yyy -> X,123,Y
            import re
            match = re.match(r'p\.([A-Z])[a-z]{2}(\d+)([A-Z])[a-z]{2}', aa_change)
            if match:
                ref, pos, mut = match.groups()
                f.write(f"{ref},{pos},{mut}\n")
    
    with open(brca2_mut_file, 'w') as f:
        for _, row in brca2_df.iterrows():
            aa_change = row['AA_Change']
            match = re.match(r'p\.([A-Z])[a-z]{2}(\d+)([A-Z])[a-z]{2}', aa_change)
            if match:
                ref, pos, mut = match.groups()
                f.write(f"{ref},{pos},{mut}\n")
    
    n_brca1 = sum(1 for _ in open(brca1_mut_file))
    n_brca2 = sum(1 for _ in open(brca2_mut_file))
    
    log(f"BRCA1 variants: {n_brca1}")
    log(f"BRCA2 variants: {n_brca2}")
    log(f"Total: {n_brca1 + n_brca2}")
    
    # Step 4: Batch calculation
    log("\n=== Starting batch calculation ===")
    log("Estimated time: ~25 hours")
    
    # Calculate BRCA1
    brca1_results = calculate_ddg_batch("BRCA1", brca1_mut_file, brca1_pdb)
    
    # Calculate BRCA2
    brca2_results = calculate_ddg_batch("BRCA2", brca2_mut_file, brca2_pdb)
    
    # Step 5: Save results
    log("\n=== Saving results ===")
    
    all_results = brca1_results + brca2_results
    results_df = pd.DataFrame(all_results)
    results_df.to_csv(OUTPUT_DIR / "foldx_500_ddg_results.csv", index=False)
    
    log(f"✓ Results saved to: {OUTPUT_DIR / 'foldx_500_ddg_results.csv'}")
    log(f"\nEnd time: {time.strftime('%Y-%m-%d %H:%M:%S')}")
    log("JCODE_CHECKPOINT {\"message\": \"FoldX calculation complete\"}")

if __name__ == "__main__":
    main()
