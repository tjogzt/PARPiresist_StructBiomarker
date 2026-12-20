#!/usr/bin/env python3
"""
DDGun3D ΔΔG recomputation for BRCA ordered-region missense variants.

Why this engine: the confirmed plan asked for real FoldX 5.1 BuildModel, but
every FoldX 5.x binary available crashes in BuildModel on macOS>=26 and on
Linux (see ~/.hermes/skills/.archive/protein-folding-pipeline/references/
foldx-debugging.md). OpenMM single-structure minimization failed its no-op
self-consistency test (see results/_openmm_work / reports/_audit/decisions.md).
DDGun3D is a published, untrained, structure-based stability predictor
(Montanucci et al., BMC Bioinformatics 2019; used for BRCA1/2 in
Gnanaolivu & Hart 2024, PMC11490748). It is the physics/structure-based engine
we can actually run and validate.

Inputs are built on the fly:
  - one-hot sequence profile (place-holder MSA: single sequence)
  - relative solvent accessibility from Biopython Shrake-Rupley (Tien maxASA)
  - experimental PDB (1JNX BRCA1 BRCT, 1JM7 BRCA1 RING, 1N0W BRCA2 BRC4)

Sign convention: DDGun's evolScore1 = BLOSUM(prof, mut) - BLOSUM(prof, wt),
so a deleterious substitution is NEGATIVE. We report ddg_ddgun3d as-is and
also |ddg| (destabilizing magnitude) for the fair comparison with BLOSUM62.

Output: results/ddgun3d_ddg_ordered_results.csv
"""
import os, sys, warnings, json
from pathlib import Path
import numpy as np
import pandas as pd

warnings.filterwarnings('ignore')

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / 'results' / 'ddgun3d_ddg_ordered_results.csv'
WORK = ROOT / 'results' / '_ddgun3d_work'
WORK.mkdir(parents=True, exist_ok=True)

AA3 = {'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G',
       'HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S',
       'THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
AA1 = {v:k for k,v in AA3.items()}

# experimental structure, chain, and the original-numbering range they cover
STRUCTS = {
    '1JNX': {'file': ROOT/'structural_biomarker/pdb_files/1JNX.pdb', 'chain': 'X', 'lo': 1649, 'hi': 1859},
    '1JM7': {'file': ROOT/'structural_biomarker/pdb_files/1JM7.pdb', 'chain': 'A', 'lo': 1,    'hi': 103},
    '1N0W': {'file': ROOT/'data/foldx_structures/1N0W.pdb',       'chain': 'B', 'lo': 1519, 'hi': 1551},
}

MAXASA = {'ALA':129,'ARG':274,'ASP':193,'GLU':223,'GLY':104,'HIS':224,'ILE':197,'LEU':201,
          'LYS':236,'MET':224,'PHE':240,'PRO':159,'SER':155,'THR':172,'TRP':285,'TYR':263,
          'VAL':174,'CYS':167}


def map_structure(gene, pos):
    if gene == 'BRCA1':
        if 1649 <= pos <= 1859: return '1JNX'
        if 1 <= pos <= 103: return '1JM7'
    if gene == 'BRCA2' and 1519 <= pos <= 1551: return '1N0W'
    return None


def prepare_structure_inputs(pdbid, info):
    """Build lowercase PDB, sequence profile (one-hot), and accessibility file."""
    from Bio.PDB import PDBParser
    from Bio.PDB.SASA import ShrakeRupley
    from ddgun.aa import one_letter_codes

    pdb_in = info['file']
    pdb_out = WORK / f'{pdbid.lower()}.pdb'
    pdb_out.write_text(Path(pdb_in).read_text())

    parser = PDBParser(QUIET=True)
    structure = parser.get_structure(pdbid, str(pdb_out))
    model = structure[0]
    chain_id = info['chain']
    chain = model[chain_id]

    sr = ShrakeRupley()
    sr.compute(chain, level='R')

    rows = []  # (pdb_resnum, seq_index, resname, rsa)
    seq_index = 0
    for res in chain:
        if res.id[0] != ' ':
            continue
        seq_index += 1
        rn = res.get_resname()
        rsa = int(round(100 * min(res.sasa, 9999) / MAXASA.get(rn, 200)))
        rsa = max(0, min(100, rsa))
        rows.append((res.id[1], seq_index, rn, rsa))

    acc = WORK / f'{pdbid.lower()}{chain_id}.dssp_parsed'
    with open(acc, 'w') as f:
        for pdbnum, _, _, rsa in rows:
            f.write(f'{pdbnum} {rsa}\n')

    prof = WORK / f'{pdbid.lower()}{chain_id}.prof'
    with open(prof, 'w') as f:
        f.write('POS ' + ' '.join(one_letter_codes) + '\n')
        for pdbnum, si, rn, _ in rows:
            aa = AA3.get(rn, 'A')
            vals = ['0.0'] * 20
            vals[one_letter_codes.index(aa)] = '2.0'
            f.write(f'{si} ' + ' '.join(vals) + '\n')

    # pdb residue number -> seq index
    pdbnum_to_seq = {str(p): si for p, si, _, _ in rows}
    return str(pdb_out), str(prof), str(acc), pdbnum_to_seq


def main():
    from ddgun import ddgun
    from ddgun.aa import Substitution

    feat = pd.read_csv(ROOT/'data/processed/features_scored.csv')
    feat['pdb'] = feat.apply(lambda r: map_structure(r['Gene'], int(r['Position'])), axis=1)
    cov = feat[feat['pdb'].notna()].copy()
    print(f'variants mapped to experimental structures: {len(cov)}')

    def to1(x):
        x = str(x).strip()
        if x.upper() in AA3: return AA3[x.upper()]
        if len(x) == 1: return x.upper()
        return x
    cov['Ref1'] = cov['Ref_AA'].map(to1)
    cov['Alt1'] = cov['Alt_AA'].map(to1)

    prepared = {}
    for pdbid, info in STRUCTS.items():
        prepared[pdbid] = prepare_structure_inputs(pdbid, info)
        print(f'prepared {pdbid} chain {info["chain"]}')

    rows = []
    for _, r in cov.iterrows():
        pdbid = r['pdb']
        info = STRUCTS[pdbid]
        pdbout, prof, acc, pdb2seq = prepared[pdbid]
        pdbnum = str(int(r['Position']))
        seq_index = pdb2seq.get(pdbnum)
        if seq_index is None:
            rows.append({**r.to_dict(), 'ddg_ddgun3d': np.nan, 'detail': 'pdbnum_not_in_chain'})
            continue
        wt, mut = r['Ref1'], r['Alt1']
        if wt not in AA3.values() or mut not in AA3.values():
            rows.append({**r.to_dict(), 'ddg_ddgun3d': np.nan, 'detail': f'nonstandard:{wt}>{mut}'})
            continue
        try:
            sub = Substitution(wt, mut, seq_index)
            ddg = ddgun.ddgun_3d(sub, prof, pdbout, info['chain'], acc)
            rows.append({**r.to_dict(), 'ddg_ddgun3d': float(ddg), 'detail': 'ok'})
        except Exception as e:
            rows.append({**r.to_dict(), 'ddg_ddgun3d': np.nan,
                         'detail': f'ERROR:{type(e).__name__}:{str(e)[:100]}'})

    out = pd.DataFrame(rows)
    keep = ['Gene','Position','Ref_AA','Alt_AA','AA_Change','Label','Domain','pdb','ddg_ddgun3d','detail']
    out = out[keep]
    out.to_csv(OUT, index=False)
    print(f'saved {OUT}')
    print('computed:', out['ddg_ddgun3d'].notna().sum(), '/', len(out))
    print(out['detail'].value_counts().head(10).to_string())


if __name__ == '__main__':
    main()
