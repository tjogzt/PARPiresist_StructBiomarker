#!/usr/bin/env python3
"""
Real FoldX 5.1 BuildModel ΔΔG for BRCA ordered-region variants.

Engine: FoldX 5.1 arm64 binary from the newly-downloaded foldx5_MacSilicon_0.zip
(with rotabase.txt and full molecules/). Classic mutation format is required:
    <wt1><chain><pos><mut1>;   e.g.  VX1688L;
Comma format (V,1688,L) crashes this build with std::out_of_range.

Workflow per variant (independent run, number of runs = 5):
  - use RepairPDB-optimised experimental structure (1JNX/1JM7/1N0W)
  - write individual_list.txt with one mutation in classic format
  - run: foldx --command=BuildModel --pdb=<pdb> --mutant-file=individual_list.txt
              --numberOfRuns=5 --out-pdb=false
  - parse Average_<pdb>.fxout  ->  total energy (kcal/mol) = ΔΔG, SD across runs

Outputs:
  results/foldx_buildmodel_ordered_results.csv   (644-cohort unique variants)
  results/foldx_buildmodel_172_results.csv       (172-cohort unique variants)
Sign convention: FoldX ΔΔG positive = destabilising.
"""
import os, sys, re, json, shutil, subprocess, tempfile, time, warnings
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
import pandas as pd, numpy as np

warnings.filterwarnings('ignore')

ROOT = Path(__file__).resolve().parents[1]
FOLDX_DIR = Path('/tmp/foldx_new5')          # extracted new FoldX 5.1 (arm64) + rotabase
FOLDX_BIN = FOLDX_DIR / 'foldx5.1_20261231'
WORK = ROOT / 'results' / '_foldx_buildmodel_work'
WORK.mkdir(parents=True, exist_ok=True)

AA3 = {'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G',
       'HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T',
       'TRP':'W','TYR':'Y','VAL':'V'}

STRUCT = {
    '1JNX': {'pdb': '1JNX_Repair.pdb', 'chain': 'X', 'lo': 1649, 'hi': 1859},
    '1JM7': {'pdb': '1JM7_Repair.pdb', 'chain': 'A', 'lo': 1,    'hi': 103},
    '1N0W': {'pdb': '1N0W_Repair.pdb', 'chain': 'B', 'lo': 1519, 'hi': 1551},
}


def to1(x):
    x = str(x).strip().upper()
    if x in AA3: return AA3[x]
    if len(x) == 1: return x
    return x


def map_struct(gene, pos):
    if gene == 'BRCA1':
        if 1649 <= pos <= 1859: return '1JNX'
        if 1 <= pos <= 103: return '1JM7'
    if gene == 'BRCA2' and 1519 <= pos <= 1551: return '1N0W'
    return None


def run_one(args):
    gene, pos, ref1, alt1 = args
    pdbid = map_struct(gene, pos)
    if pdbid is None:
        return (gene, pos, ref1, alt1, None, None, 'no_structure')
    info = STRUCT[pdbid]
    tag = f'{gene}_{pos}_{ref1}_{alt1}'
    wd = WORK / tag
    if wd.exists(): shutil.rmtree(wd)
    wd.mkdir(parents=True)
    # per-run links to FoldX resources
    os.symlink(FOLDX_DIR / 'rotabase.txt', wd / 'rotabase.txt')
    os.symlink(FOLDX_DIR / 'molecules', wd / 'molecules')
    shutil.copy(FOLDX_DIR / info['pdb'], wd / info['pdb'])
    mut = f'{ref1}{info["chain"]}{pos}{alt1};'
    (wd / 'individual_list.txt').write_text(mut + '\n')
    try:
        r = subprocess.run(
            [str(FOLDX_BIN), '--command=BuildModel', f'--pdb={info["pdb"]}',
             '--mutant-file=individual_list.txt', '--numberOfRuns=5', '--out-pdb=false'],
            cwd=wd, capture_output=True, text=True, timeout=900)
        avg = wd / f'Average_{pdbid}_Repair.fxout'
        if not avg.exists():
            avg = wd / f'Average_{info["pdb"].replace(".pdb","")}.fxout'
        if not avg.exists():
            return (gene, pos, ref1, alt1, None, None, f'no_average_rc{r.returncode}')
        lines = avg.read_text().splitlines()
        # header line starts with Pdb\tSD\ttotal energy
        hdr = None
        for i, l in enumerate(lines):
            if l.startswith('Pdb\tSD\ttotal energy'):
                hdr = i; break
        if hdr is None:
            return (gene, pos, ref1, alt1, None, None, 'no_header')
        row = lines[hdr + 1].split('\t')
        ddg = float(row[2]); sd = float(row[1])
        if not np.isfinite(ddg):
            return (gene, pos, ref1, alt1, None, None, 'nonfinite')
        return (gene, pos, ref1, alt1, ddg, sd, 'ok')
    except subprocess.TimeoutExpired:
        return (gene, pos, ref1, alt1, None, None, 'timeout')
    except Exception as e:
        return (gene, pos, ref1, alt1, None, None, f'error:{type(e).__name__}:{str(e)[:80]}')
    finally:
        # keep outputs but free big transient files
        for f in ('1JNX_Repair.pdb', '1JM7_Repair.pdb', '1N0W_Repair.pdb'):
            p = wd / f
            if p.exists(): p.unlink()


def main():
    print('FoldX BuildModel ordered-region pipeline', flush=True)
    # ---- 644 cohort (dedupe) ----
    d = pd.read_csv(ROOT / 'data/processed/features_scored.csv')
    d['pdbid'] = d.apply(lambda r: map_struct(r['Gene'], int(r['Position'])), axis=1)
    cov = d[d['pdbid'].notna()].copy()
    cov['ref1'] = cov['Ref_AA'].map(to1); cov['alt1'] = cov['Alt_AA'].map(to1)
    cov['key'] = list(zip(cov['Gene'], cov['Position'].astype(int), cov['ref1'], cov['alt1']))
    uniq = cov.drop_duplicates('key')[['key']].reset_index(drop=True)
    print('644 mapped rows', len(cov), 'unique variants', len(uniq), flush=True)

    tasks = list(uniq['key'])
    results = []
    with ProcessPoolExecutor(max_workers=10) as ex:
        futs = [ex.submit(run_one, t) for t in tasks]
        for i, f in enumerate(as_completed(futs), 1):
            results.append(f.result())
            if i % 10 == 0 or i == len(tasks):
                print(f'  progress {i}/{len(tasks)}', flush=True)
    res = pd.DataFrame(results, columns=['Gene', 'Position', 'ref1', 'alt1', 'foldx_ddg', 'foldx_sd', 'status'])
    res.to_csv(ROOT / 'results/foldx_buildmodel_ordered_results.csv', index=False)
    print('644 done. status:', res['status'].value_counts().to_dict(), flush=True)
    print('computed:', res['foldx_ddg'].notna().sum(), '/', len(res), flush=True)

    # ---- 172 cohort ----
    d2 = pd.read_csv(ROOT / 'data/processed/features_172_variants.csv')
    d2['pdbid'] = d2.apply(lambda r: map_struct(r['Gene'], int(r['Position'])), axis=1)
    c2 = d2[d2['pdbid'].notna()].copy()
    def parse(m):
        mm = re.match(r'p\.([A-Z])(\d+)([A-Z])', str(m))
        return (mm.group(1), int(mm.group(2)), mm.group(3)) if mm else (None, None, None)
    p = c2['Mutation'].map(parse)
    c2['ref1'] = [x[0] for x in p]; c2['pos2'] = [x[1] for x in p]; c2['alt1'] = [x[2] for x in p]
    c2['key'] = list(zip(c2['Gene'], c2['pos2'], c2['ref1'], c2['alt1']))
    tasks2 = list(c2['key'].drop_duplicates())
    print('172 mapped', len(c2), 'unique', len(tasks2), flush=True)
    results2 = []
    with ProcessPoolExecutor(max_workers=10) as ex:
        futs = [ex.submit(run_one, t) for t in tasks2]
        for f in as_completed(futs):
            results2.append(f.result())
    res2 = pd.DataFrame(results2, columns=['Gene', 'Position', 'ref1', 'alt1', 'foldx_ddg', 'foldx_sd', 'status'])
    res2.to_csv(ROOT / 'results/foldx_buildmodel_172_results.csv', index=False)
    print('172 done. status:', res2['status'].value_counts().to_dict(), flush=True)
    print('computed:', res2['foldx_ddg'].notna().sum(), '/', len(res2), flush=True)


if __name__ == '__main__':
    main()
