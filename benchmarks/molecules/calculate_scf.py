"""Neutral diatomic HF/DFT pilot driver; historical calculate.py is unchanged."""
from __future__ import annotations
import argparse
import hashlib
import importlib.util
import json
import math
import platform
import sys
import time
from datetime import datetime, timezone
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SHARED = ROOT.parent / 'atoms' / 'calculate.py'
_spec = importlib.util.spec_from_file_location('_atomic_io', SHARED)
_shared = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_shared)
BASES, METHODS = _shared.BASES, _shared.METHODS
OUTPUT = ROOT / 'outputs' / 'scf'
# Neutral spectroscopic ground-state multiplicities; geometry seeds are approximate
# pilot inputs, NOT an experimental reference dataset or optimized geometries.
SYSTEMS = {'H2': ('H','H',0,0.74), 'LiH': ('Li','H',0,1.60),
           'N2': ('N','N',0,1.10), 'O2': ('O','O',2,1.21),
           'CO': ('C','O',0,1.13), 'HF': ('H','F',0,0.92),
           'NO': ('N','O',1,1.15), 'F2': ('F','F',0,1.41)}
KEYS = ('molecule','atom_a','atom_b','charge','spin','distance_angstrom','basis','method')
PROPS = ('energy_hartree','energy_ev','s2','spin_excess','dipole_debye',
         'homo_ev','lumo_ev','orbital_gap_ev','gap_alpha_ev','gap_beta_ev')
FIELDS = KEYS + ('solver','guess','stage','status','target_s2',*PROPS,'message')


def parse_args(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--molecules',nargs='+',choices=SYSTEMS,default=['H2','CO','O2'])
    p.add_argument('--distances',nargs='+',type=float,help='Angstrom; common distances; otherwise each molecule has one pilot geometry')
    p.add_argument('--spin',type=int,help='Override 2S for one molecule (diagnostic only)')
    p.add_argument('--reverse',action='store_true',help='Reverse atom order for an independent diagnostic run')
    p.add_argument('--bases',nargs='+',choices=BASES,default=['cc-pVDZ'])
    p.add_argument('--methods',nargs='+',choices=METHODS,default=['RHF','UHF','RKS_pbe0','UKS_pbe0'])
    p.add_argument('--guesses',nargs='+',choices=['atom','minao','1e','localized_h2'],default=['atom','minao'])
    p.add_argument('--grid-level',type=int,default=5)
    p.add_argument('--threads',type=int,default=2)
    p.add_argument('--max-memory',type=int,default=3000,help='PySCF memory target in MB, not a hard process limit')
    p.add_argument('--conv-tol',type=float,default=1e-10)
    p.add_argument('--conv-tol-grad',type=float,default=1e-6)
    p.add_argument('--max-cycle',type=int,default=150)
    p.add_argument('--run-name',required=True)
    p.add_argument('--resume',action='store_true')
    a=p.parse_args(argv)
    for k in ('molecules','bases','methods','guesses','distances'):
        if getattr(a,k) is not None: setattr(a,k,list(dict.fromkeys(getattr(a,k))))
    if not a.run_name or not all(c.isascii() and (c.isalnum() or c in '_-') for c in a.run_name):
        p.error('Invalid run name')
    if not 0<=a.grid_level<=9 or min(a.threads,a.max_memory,a.max_cycle)<1 or not all(math.isfinite(v) and v>0 for v in (a.conv_tol,a.conv_tol_grad,*(a.distances or []))):
        p.error('Invalid numerical settings or distance')
    if a.spin is not None and len(a.molecules)!=1: p.error('--spin requires exactly one molecule')
    try: cases(a)
    except ValueError as e: p.error(str(e))
    return a


def cases(args):
    out=[]
    for name in args.molecules:
        a,b,s,r=SYSTEMS[name]
        if args.reverse: a,b=b,a
        if args.spin is not None: s=args.spin
        ne=_shared.ATOMS[a][0]+_shared.ATOMS[b][0]
        if not 0<=s<=ne or (ne-s)%2: raise ValueError(f'Invalid 2S={s} for {name} ({ne} electrons)')
        out.extend((name,a,b,0,s,d,basis,method) for d,basis,method in product(args.distances or [r],args.bases,args.methods))
    if 'localized_h2' in args.guesses and any(
            c[0] != 'H2' or c[3] != 0 or c[4] != 0 or _shared.solver_name(c[-1], c[4]) not in ('UHF','UKS')
            for c in out):
        raise ValueError('localized_h2 requires neutral H2, spin=0, and UHF/UKS methods only')
    return out


def localized_h2_density(mol):
    """One alpha electron on H A, one beta on H B; AO metric normalized.

    The first AO on each H is used as a seed, not an optimized atomic orbital.
    SCF remains unconstrained after initialization.
    """
    import numpy as np
    if mol.natm != 2 or mol.nelec != (1,1) or any(mol.atom_charge(i) != 1 for i in range(2)):
        raise ValueError('Localized seed requires neutral H2 with one electron per spin')
    overlap = np.asarray(mol.intor_symmetric('int1e_ovlp'), dtype=float)
    slices = mol.aoslice_by_atom()
    n = overlap.shape[0]
    if overlap.shape != (n,n) or not np.isfinite(overlap).all():
        raise ValueError('Invalid AO overlap')
    dm = np.zeros((2,n,n))
    for i in range(2):
        start, stop = map(int, slices[i,2:4])
        if not 0 <= start < stop <= n or overlap[start,start] <= 0:
            raise ValueError('Invalid hydrogen AO block')
        dm[i,start,start] = 1.0 / overlap[start,start]
    if not np.allclose(np.einsum('sij,ji->s', dm, overlap), [1.,1.], atol=1e-12, rtol=0):
        raise ValueError('Incorrect electron count in localized seed')
    return dm


def frontier(energy, occupation, solver, scale):
    """Integer occupations only; RO open-shell orbital energies not compared."""
    import numpy as np
    e=np.asarray(energy,dtype=float); o=np.asarray(occupation,dtype=float)
    result={k:None for k in ('homo_ev','lumo_ev','orbital_gap_ev','gap_alpha_ev','gap_beta_ev')}
    if solver in ('ROHF','ROKS'): return result
    if e.shape!=o.shape or not np.isfinite(e).all() or not np.isfinite(o).all(): raise ValueError('Invalid orbital arrays')
    if solver in ('UHF','UKS'):
        if e.ndim!=2 or e.shape[0]!=2: raise ValueError('Expected alpha and beta arrays')
        for j,label in enumerate(('alpha','beta')):
            q=frontier(e[j],o[j], 'spin_channel',scale)
            result[f'gap_{label}_ev']=q['orbital_gap_ev']
        limit=1
    else:
        if e.ndim!=1: raise ValueError('Expected one orbital array')
        limit=1 if solver=='spin_channel' else 2
    occupied=np.isclose(o,limit,atol=1e-8,rtol=0); virtual=np.isclose(o,0,atol=1e-8,rtol=0)
    if not (occupied|virtual).all(): raise ValueError('Noninteger orbital occupations')
    h=float(e[occupied].max())*scale if occupied.any() else None
    l=float(e[virtual].min())*scale if virtual.any() else None
    result.update(homo_ev=h,lumo_ev=l,orbital_gap_ev=None if h is None or l is None else l-h)
    return result


def evaluate(case,args,gto,scf,dft,scale):
    name,a,b,q,s,r,basis,method=case
    solver=_shared.solver_name(method,s)
    target=s/2*(s/2+1)
    base=dict(zip(KEYS,case),solver=solver,target_s2=target,**{k:None for k in PROPS})
    rows=[]
    def record(mf,guess,stage,error=None):
        row=dict(base,guess=guess,stage=stage,status='error' if error is not None else 'not_converged',message='')
        if error is not None: row['message']=str(error)
        else:
            e=float(mf.e_tot)
            if math.isfinite(e):
                row.update(energy_hartree=e,energy_ev=e*scale)
                if mf.converged: row['status']='converged'
            if row['status']=='converged':
                notes=[]
                try:
                    ss=float(mf.spin_square()[0])
                    if math.isfinite(ss): row.update(s2=ss,spin_excess=ss-target)
                    else: notes.append('Nonfinite spin diagnostic')
                except Exception as exc: notes.append(f'Spin: {exc}')
                try:
                    row.update(frontier(mf.mo_energy,mf.mo_occ,solver,scale))
                    if solver in ('ROHF','ROKS'): notes.append('RO open-shell orbital gap not defined in this pilot')
                except Exception as exc: notes.append(f'Orbitals: {exc}')
                try:
                    dip=math.sqrt(sum(float(x)**2 for x in mf.dip_moment(unit='Debye',verbose=0)))
                    if math.isfinite(dip): row['dipole_debye']=dip
                    else: notes.append('Nonfinite dipole')
                except Exception as exc: notes.append(f'Dipole: {exc}')
                row['message']='; '.join(notes)
        rows.append(row)
    for guess in args.guesses:
        try:
            mol=gto.M(atom=[(a,(0,0,0)),(b,(0,0,r))],basis=basis,charge=q,spin=s,unit='Angstrom',verbose=0,max_memory=args.max_memory)
            mf=getattr(dft if 'KS' in solver else scf,solver)(mol)
            if 'KS' in solver: mf.xc=method.split('_',1)[1]; mf.grids.level=args.grid_level
            mf.conv_tol=args.conv_tol; mf.conv_tol_grad=args.conv_tol_grad
            mf.max_cycle=args.max_cycle; mf.chkfile=None
            if guess == 'localized_h2':
                mf.kernel(dm0=localized_h2_density(mol))
            else:
                mf.init_guess=guess; mf.kernel()
            record(mf,guess,'scf')
        except Exception as exc:
            record(None,guess,'scf',exc); continue
        if rows[-1]['status']!='converged' and mf.mo_coeff is not None:
            try:
                dm=mf.make_rdm1(); newton=mf.newton(); newton.max_cycle=args.max_cycle
                newton.conv_tol=args.conv_tol; newton.conv_tol_grad=args.conv_tol_grad
                newton.kernel(dm0=dm); record(newton,guess,'newton')
            except Exception as exc: record(None,guess,'newton',exc)
    return rows


def best(rows):
    good=[r for r in rows if r['status']=='converged' and r['energy_hartree'] is not None and math.isfinite(r['energy_hartree'])]
    return min(good,key=lambda r:r['energy_hartree']) if good else dict(rows[-1],status='failed',**{k:None for k in PROPS})


def config(args,versions):
    digest=lambda p:hashlib.sha256(p.read_text(encoding='utf-8').encode()).hexdigest()
    data=dict(checkpoint_version=1,settings={k:v for k,v in vars(args).items() if k not in ('run_name','resume')},software=versions,
              code_sha256=digest(Path(__file__)),shared_sha256=digest(SHARED),case_inventory=[list(c) for c in cases(args)])
    return data,hashlib.sha256(json.dumps(data,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()


def load(directory,inventory,fingerprint):
    found={}
    for p in sorted(directory.glob('case_*.json')):
        d=json.loads(p.read_text(encoding='utf-8')); i=d.get('index'); rows=d.get('rows'); elapsed=d.get('elapsed_seconds')
        if (type(i) is not int or not 0<=i<len(inventory) or p.name!=f'case_{i:06d}.json' or i in found
            or d.get('configuration_id')!=fingerprint or d.get('case')!=list(inventory[i]) or not isinstance(rows,list) or not rows
            or not isinstance(elapsed,(int,float)) or not math.isfinite(elapsed) or elapsed<0
            or any(not isinstance(row,dict) or set(row)!=set(FIELDS) or tuple(row[k] for k in KEYS)!=inventory[i] for row in rows)):
            raise ValueError(f'Invalid checkpoint: {p}')
        found[i]=d
    return found


def export(out,found):
    data=[found[i] for i in sorted(found)]; selected=[best(d['rows']) for d in data]
    _shared.write_csv(out/'energies.csv',FIELDS,selected)
    _shared.write_csv(out/'attempts.csv',FIELDS,(r for d in data for r in d['rows']))
    _shared.write_csv(out/'timing.csv',KEYS+('elapsed_seconds','status'),(dict(zip(KEYS,d['case']),elapsed_seconds=d['elapsed_seconds'],status=r['status']) for d,r in zip(data,selected)))


def run(out,args,versions,calculator):
    inventory=cases(args); payload,fingerprint=config(args,versions)
    if not args.resume: out.mkdir(parents=True,exist_ok=False)
    elif not out.is_dir(): raise ValueError('Run not found')
    with _shared.run_lock(out):
        directory=_shared.init_checkpoint(out,payload,fingerprint,args.resume)
        found=load(directory,inventory,fingerprint); export(out,found)
        print(f'Recovered {len(found)}/{len(inventory)} finalized cases',flush=True)
        for i,c in enumerate(inventory):
            if i in found: continue
            t=time.perf_counter(); rows=calculator(c); elapsed=time.perf_counter()-t
            d=dict(index=i,case=list(c),configuration_id=fingerprint,rows=rows,elapsed_seconds=elapsed)
            _shared.write_json(directory/f'case_{i:06d}.json',d); found[i]=d; export(out,found)
            r=best(rows)
            print(f'[{len(found)}/{len(inventory)}] {c} {r["solver"]}: {r["status"]}, E={r["energy_hartree"]}, S2={r["s2"]}, {elapsed:.2f}s',flush=True)
        failures=sum(best(d['rows'])['status']!='converged' for d in found.values())
        print(f'Saved to {out}; failed cases: {failures}/{len(inventory)}',flush=True)
        return int(failures>0)


def main(argv=None):
    args=parse_args(argv)
    import numpy, scipy, pyscf
    from scipy.constants import physical_constants
    from pyscf import gto,scf,dft,lib
    lib.num_threads(args.threads); scale=physical_constants['Hartree energy in eV'][0]
    versions=dict(python=sys.version,platform=platform.platform(),pyscf=pyscf.__version__,numpy=numpy.__version__,scipy=scipy.__version__,hartree_to_ev=scale)
    try: return run(OUTPUT/args.run_name,args,versions,lambda c:evaluate(c,args,gto,scf,dft,scale))
    except KeyboardInterrupt:
        print('Interrupted; finalized cases preserved. Repeat identical command with --resume.',file=sys.stderr); return 130
    except (ValueError,RuntimeError,OSError) as exc:
        print(f'Run stopped: {exc}',file=sys.stderr); return 2

if __name__=='__main__': sys.exit(main())
