"""Read-only audit of historical diatomic data. No PySCF required."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
REFERENCE = ROOT / 'data' / 'reference'
FILES = ('raw_data.csv', 'sorted_raw_data.csv', 'FM_DFT_data.csv', 'FM_HF_data.csv')
KEYS = ['atom', 'other_atom', 'distance', 'basis', 'method']
EH_EV = 27.211386245988


def inspect_table(data):
    required = set(KEYS + ['totalE'])
    if not required.issubset(data.columns):
        raise ValueError(f'Missing columns: {required - set(data.columns)}')
    if not np.isfinite(data.totalE).all():
        raise ValueError('Nonfinite energy in reference table')
    keys = KEYS + [c for c in ('charge', 'spin') if c in data.columns]
    if data.duplicated(keys).any():
        raise ValueError('Duplicate ordered keys in reference table')
    mol = data[data.other_atom.notna()].copy()
    if not len(mol) or not np.isfinite(mol.distance).all():
        raise ValueError('Missing molecular distances')
    mol['a'] = mol[['atom', 'other_atom']].min(axis=1)
    mol['b'] = mol[['atom', 'other_atom']].max(axis=1)
    group = ['a', 'b', 'basis', 'method', 'distance'] + [c for c in ('charge', 'spin') if c in mol]
    g = mol[mol.a != mol.b].groupby(group, dropna=False).totalE.agg(['min', 'max', 'size']).reset_index()
    g = g[g['size'] == 2].copy()
    g['delta_ev'] = (g['max'] - g['min']) * EH_EV
    g = g.sort_values('delta_ev', ascending=False)
    curvekeys = ['atom', 'other_atom', 'basis', 'method'] + [c for c in ('charge', 'spin') if c in mol]
    curves = mol.groupby(curvekeys, dropna=False)
    minima = mol.loc[curves.totalE.idxmin()].copy()
    bounds = curves.distance.agg(r_min='min', r_max='max').reset_index()
    minima = minima.merge(bounds, on=curvekeys, validate='one_to_one')
    minima['boundary_minimum'] = (minima.distance == minima.r_min) | (minima.distance == minima.r_max)
    stats = dict(rows=len(data), atomic_rows=len(data)-len(mol), molecular_rows=len(mol),
                 unordered_pairs=int(mol.groupby(['a', 'b']).ngroups), ordered_curves=len(minima),
                 boundary_minima=int(minima.boundary_minimum.sum()), reversed_comparisons=len(g),
                 above_1mev=int((g.delta_ev > .001).sum()), above_0p1ev=int((g.delta_ev > .1).sum()),
                 max_reversed_delta_ev=float(g.delta_ev.max()) if len(g) else None,
                 spin_column_present='spin' in data, charge_column_present='charge' in data)
    return stats, g, minima


def compare_tables(left, right):
    m = left.merge(right, on=KEYS, how='outer', suffixes=('_left','_right'), indicator=True, validate='one_to_one')
    both = m[m._merge == 'both'].copy()
    both['delta_ev'] = abs(both.totalE_left-both.totalE_right)*EH_EV
    stats = dict(shared=len(both), left_only=int((m._merge=='left_only').sum()), right_only=int((m._merge=='right_only').sum()),
                 above_1mev=int((both.delta_ev>.001).sum()), above_0p1ev=int((both.delta_ev>.1).sum()),
                 max_delta_ev=float(both.delta_ev.max()) if len(both) else None)
    return stats, both.sort_values('delta_ev', ascending=False)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=ROOT/'outputs'/'reference_audit_v1')
    args=parser.parse_args()
    if args.output.exists():
        parser.error(f'Output already exists: {args.output}; choose a new directory')
    manifest=json.loads((REPO/'docs/reference_data_sha256.json').read_text())
    tables={}; artifacts={}; summary={'energy_unit_assumption':'Hartree (historical scripts); distances in angstrom', 'files':{}, 'cross_table':{}}
    for name in FILES:
        path=REFERENCE/name
        sha=hashlib.sha256(path.read_bytes()).hexdigest()
        if sha != manifest[path.relative_to(REPO).as_posix()]:
            raise ValueError(f'Reference checksum mismatch: {name}')
        tables[name]=pd.read_csv(path)
        stats, rev, minima=inspect_table(tables[name]); stats['sha256']=sha
        summary['files'][name]=stats
        artifacts[path.stem+'_reversed.csv']=rev
        artifacts[path.stem+'_minima.csv']=minima
    for label,left,right in [('raw_vs_sorted','raw_data.csv','sorted_raw_data.csv'),('fm_dft_vs_raw','FM_DFT_data.csv','raw_data.csv')]:
        stats, pairs=compare_tables(tables[left],tables[right]);summary['cross_table'][label]=stats
        artifacts[label+'.csv']=pairs
    args.output.mkdir(parents=True, exist_ok=False)
    for name,df in artifacts.items(): df.to_csv(args.output/name,index=False)
    (args.output/'summary.json').write_text(json.dumps(summary,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(summary,indent=2));print(f'Saved to {args.output.resolve()}')


if __name__=='__main__':
    main()
