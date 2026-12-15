"""Audit finalized atomic SCF attempts and optionally probe internal orbital stability.

Never modifies the production campaign. A stability probe reconstructs orbitals;
it cannot establish the stability of the original unsaved determinant.
"""
from __future__ import annotations
import argparse
from collections import defaultdict
import hashlib
import json
import math
from pathlib import Path
import platform
import sys
import time

import calculate as calc
from merge_runs import TIMING, table, key

ENERGY_TOL = 1e-6  # Hartree
S2_TOL = 1e-5
AUDIT_FIELDS = (*calc.CASE_FIELDS, 'elapsed_seconds', 'n_attempts', 'n_converged',
                'n_failed', 'n_newton', 'selected_guess', 'selected_stage',
                'energy_spread_hartree', 'energy_spread_ev', 'spin_excess')
PROBE_FIELDS = (*calc.CASE_FIELDS, 'reference_guess', 'reference_stage', 'reference_energy_hartree',
                'reference_s2', 'rerun_stage', 'rerun_energy_hartree', 'rerun_s2',
                'delta_hartree', 'delta_s2', 'energy_spin_match', 'internal_status',
                'scf_seconds', 'stability_seconds', 'message')


def digest(data):
    return hashlib.sha256(data).hexdigest()


def load(run):
    meta = json.loads((run/'metadata.json').read_text(encoding='utf-8'))
    if meta['kind'] != 'merged_scf_runs':
        raise ValueError('Expected a merged SCF run')
    data = {n:(run/n).read_bytes() for n in ('energies.csv','attempts.csv','timing.csv','source_index.csv')}
    for n,b in data.items():
        if digest(b) != meta['output_sha256'][n]:
            raise ValueError(f'Hash mismatch: {n}')
    return meta, table(data['energies.csv'],calc.FIELDS), table(data['attempts.csv'],calc.FIELDS), table(data['timing.csv'],TIMING)


def audit(energies, attempts, timings, hartree_ev):
    groups = defaultdict(list)
    for r in attempts:
        groups[key(r)].append(r)
    ts = {key(r):r for r in timings}
    keys = {key(r) for r in energies}
    if len(keys)!=len(energies) or len(ts)!=len(timings) or keys!=set(groups) or keys!=set(ts):
        raise ValueError('Attempt/timing inventory mismatch')
    rows=[]
    for r in energies:
        k=key(r); a=groups[k]; t=ts[k]
        good=[float(x['energy_hartree']) for x in a if x['status']=='converged']
        if (not good or not all(math.isfinite(x) for x in good) or r['status']!='converged'
                or t['status']!='converged' or r not in a or float(r['energy_hartree'])!=min(good)):
            raise ValueError(f'Invalid selected attempt: {k}')
        seconds=float(t['elapsed_seconds'])
        if not math.isfinite(seconds) or seconds<0:
            raise ValueError(f'Invalid timing: {k}')
        spread=max(good)-min(good) if len(good)>1 else None
        rows.append(dict(zip(calc.CASE_FIELDS,k), elapsed_seconds=seconds, n_attempts=len(a),
                         n_converged=len(good),n_failed=len(a)-len(good),
                         n_newton=sum(x['stage']=='newton' for x in a),
                         selected_guess=r['guess'],selected_stage=r['stage'],
                         energy_spread_hartree=spread,energy_spread_ev=None if spread is None else spread*hartree_ev,
                         spin_excess=r['spin_excess']))
    return sorted(rows,key=lambda x:x['elapsed_seconds'],reverse=True)


def probe(r, settings, gto, scf, dft):
    row=dict.fromkeys(PROBE_FIELDS)
    row.update(zip(calc.CASE_FIELDS,key(r)))
    row.update(reference_guess=r['guess'],reference_stage=r['stage'],
               reference_energy_hartree=float(r['energy_hartree']),
               reference_s2=float(r['s2']) if r['s2'] else None, message='')
    if r['solver']=='analytic':
        row.update(internal_status='not_applicable',message='No electrons')
        return row
    start=time.perf_counter(); stab_start=None
    try:
        mol=gto.M(atom=f"{r['atom']} 0 0 0",basis=r['basis'],charge=int(r['charge']),
                  spin=int(r['spin']),unit='Bohr',verbose=0)
        mf=getattr(dft if r['solver']=='UKS' else scf,r['solver'])(mol)
        if r['solver']=='UKS':
            mf.xc=r['method'].split('_',1)[1];mf.grids.level=settings['grid_level']
        mf.init_guess=r['guess'];mf.conv_tol=settings['conv_tol'];mf.conv_tol_grad=settings['conv_tol_grad']
        mf.max_cycle=settings['max_cycle'];mf.chkfile=None
        mf.kernel();row['rerun_stage']='scf'
        if not mf.converged and mf.mo_coeff is not None:
            dm=mf.make_rdm1();mf=mf.newton();mf.max_cycle=settings['max_cycle'];mf.kernel(dm0=dm)
            row['rerun_stage']='newton'
        row['scf_seconds']=time.perf_counter()-start
        if not mf.converged or not math.isfinite(float(mf.e_tot)):
            row.update(internal_status='scf_failed',message='Reconstructed SCF did not converge')
            return row
        e=float(mf.e_tot);s2=float(mf.spin_square()[0])
        if not math.isfinite(s2): raise ValueError('Nonfinite spin diagnostic')
        delta=e-row['reference_energy_hartree'];ds=None if row['reference_s2'] is None else s2-row['reference_s2']
        row.update(rerun_energy_hartree=e,rerun_s2=s2,delta_hartree=delta,delta_s2=ds,
                   energy_spin_match=abs(delta)<=ENERGY_TOL and ds is not None and abs(ds)<=S2_TOL)
        # Use a plain SCF object for the stability analysis, including after Newton.
        # Retain the converged MO coefficients/occupations, not a fresh density guess.
        plain=getattr(dft if r['solver']=='UKS' else scf,r['solver'])(mol)
        if r['solver']=='UKS':
            plain.xc=mf.xc;plain.grids=mf.grids
        plain.mo_coeff=mf.mo_coeff;plain.mo_occ=mf.mo_occ;plain.mo_energy=mf.mo_energy
        plain.e_tot=mf.e_tot;plain.converged=True
        stab_start=time.perf_counter()
        _,_,stable,_=plain.stability(internal=True,external=False,return_status=True)
        if stable is None: raise ValueError('No internal stability verdict returned')
        row.update(internal_status='stable' if bool(stable) else 'unstable',
                   stability_seconds=time.perf_counter()-stab_start)
        if not row['energy_spin_match']:
            row['message']='Energy/spin mismatch: verdict applies only to the rerun'
    except Exception as exc:
        row.update(internal_status='error',message=f'{type(exc).__name__}: {exc}')
        if row['scf_seconds'] is None: row['scf_seconds']=time.perf_counter()-start
        if stab_start is not None: row['stability_seconds']=time.perf_counter()-stab_start
    return row


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--run',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--probe',action='store_true',help='Recompute selected states and test internal stability')
    p.add_argument('--atoms',nargs='+',choices=calc.ATOMS)
    p.add_argument('--bases',nargs='+',choices=calc.BASES)
    p.add_argument('--methods',nargs='+',choices=['UHF','UKS_pbe0'])
    args=p.parse_args(argv)
    out=args.output.resolve()
    try:
        meta,e,a,t=load(args.run.resolve()); settings=meta['settings']
        records=audit(e,a,t,meta['hartree_to_ev'])
        selected=[]
        if args.probe:
            if not all((args.atoms,args.bases,args.methods)):
                raise ValueError('--probe requires explicit --atoms, --bases and --methods')
            from itertools import product
            wanted=set(product(args.atoms,(0,1),args.bases,args.methods))
            selected=[r for r in e if key(r) in wanted]
            if {key(r) for r in selected}!=wanted: raise ValueError('Requested case missing')
            import numpy, scipy, pyscf
            from scipy.constants import physical_constants
            from pyscf import gto,scf,dft,lib
            versions=dict(python=sys.version,platform=platform.platform(),pyscf=pyscf.__version__,numpy=numpy.__version__,scipy=scipy.__version__,hartree_to_ev=physical_constants['Hartree energy in eV'][0])
            source=meta['compatibility_signature']
            if versions!=source['software'] or digest(Path(calc.__file__).read_text(encoding='utf-8').encode('utf-8'))!=source['code_sha256']:
                raise ValueError('Software/platform or calculate.py differs from production; probe refused')
            lib.num_threads(settings['threads'])
        elif any((args.atoms,args.bases,args.methods)):
            raise ValueError('Selection flags require --probe')
        out.mkdir(parents=True,exist_ok=False)
        manifest=dict(status='running',source=str(args.run.resolve()),source_sha256=meta['output_sha256'],
                      source_metadata_sha256=digest((args.run/'metadata.json').read_bytes()),
                      script_sha256=digest(Path(__file__).read_bytes()),settings=settings,
                      n_audit=len(records),n_requested=len(selected),energy_match_hartree=ENERGY_TOL,
                      spin_match=S2_TOL,scope='Internal real orbital rotations at fixed spin populations; no external or global stability claim')
        calc.write_json(out/'metadata.json',manifest)
        calc.write_csv(out/'attempt_diagnostics.csv',AUDIT_FIELDS,records)
        print('Slowest finalized cases:',flush=True)
        for r in records[:10]:
            print(key(r),f"{r['elapsed_seconds']:.2f}s",f"attempts={r['n_attempts']} newton={r['n_newton']} selected={r['selected_stage']}",flush=True)
        print(f"Audit: {len(records)} cases; {sum(r['n_newton']>0 for r in records)} cases with Newton attempts",flush=True)
        results=[]
        if args.probe:
            for i,r in enumerate(selected,1):
                result=probe(r,settings,gto,scf,dft);results.append(result)
                calc.write_csv(out/'stability.csv',PROBE_FIELDS,results)
                print(f'[{i}/{len(selected)}] {key(r)}: {result["internal_status"]}, match={result["energy_spin_match"]}, delta={result["delta_hartree"]}',flush=True)
        failures=sum(r['internal_status'] in ('error','scf_failed') for r in results)
        manifest.update(status='completed_with_errors' if failures else 'completed',n_probed=len(results),n_errors=failures,
                        outputs_sha256={f.name:digest(f.read_bytes()) for f in out.glob('*.csv')})
        calc.write_json(out/'metadata.json',manifest)
        print(f'Saved to {out}',flush=True);return int(failures>0)
    except KeyboardInterrupt:
        print(f'Interrupted; any finalized probe rows remain in {out}. Use a new output directory to rerun.',file=sys.stderr);return 130
    except (OSError,ValueError,KeyError,TypeError,ImportError,RuntimeError) as exc:
        print(f'Audit stopped: {exc}',file=sys.stderr);return 2

if __name__=='__main__': sys.exit(main())
