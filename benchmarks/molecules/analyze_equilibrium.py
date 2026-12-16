"""Local potential fits; no electronic structure calculations."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
from collections import defaultdict
import numpy as np
from numpy.polynomial import Polynomial

ROOT = Path(__file__).resolve().parent / 'outputs'
HA_EV = 27.211386245981
# Fixed isotopologues: 1H2, 12C16O, 16O2. References: Huber/Herzberg, NIST WebBook.
REFERENCE = {'H2': (0.74144, 4401.213, 1.00782503223, 1.00782503223, 0),
             'CO': (1.128323, 2169.814, 12., 15.99491461957, 0),
             'O2': (1.20752, 1580.193, 15.99491461957, 15.99491461957, 2)}

# Exact Step 4, 5.1 and 5.2 hashes (LF and CRLF).
# Same full-orbital H2 Hamiltonian, singlet and acceptance thresholds;
# Step 5.2 adds a dense singlet fallback and diagnostic fields.
FCI_COMPATIBLE_HASHES = frozenset(['8c1d4c1de75db8ef2f800e454b617474208b611869f4a8fa6237efb9847ffa2d', '601b9c69a04a3fdb0f77cbfdc4381443d80b9b2ba800be4b0565ee81987787df', '5724219aaf7e1a85d3cf11efb072d95457b9418d8a4ee12ebfad4be1c7704ebd', 'bc0b0cd5af9db4ede5eba03493083863a30a44cb3af6bc46e9589c07cc3ad16b', 'c9f0bbfb550650bc154838ae0c6a6941f387f108e1e64ad7029eb82b62c0bac3', 'f858e1d58a8000173c9bbd3c8093ddcfc80d7b1321fa461d5cfb5b93c710cc05'])

def fci_protocol_hash(source_hash):
    return "h2-fci-step4-qz-cli-compatible" if source_hash in FCI_COMPATIBLE_HASHES else source_hash

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def fit_local(r, e, degree, window):
    r, e = np.asarray(r, float), np.asarray(e, float)
    if len(r) < window or len(r) != len(e) or not np.all(np.isfinite(r)) or not np.all(np.isfinite(e)) or np.any(np.diff(r) <= 0):
        raise ValueError('Invalid or insufficient ordered data')
    i = int(np.argmin(e))
    if i in (0, len(e)-1):
        raise ValueError('Sampled minimum is on boundary')
    lo = max(0, min(i-window//2, len(r)-window))
    r, e = r[lo:lo+window], e[lo:lo+window]
    p = Polynomial.fit(r, e-e.min(), degree)
    roots = [float(x.real) for x in p.deriv().roots() if abs(x.imag)<1e-8 and r[0]<x.real<r[-1] and p.deriv(2)(x.real)>0]
    if len(roots)!=1:
        raise ValueError('Expected exactly one interior fitted minimum')
    x=roots[0]
    # Require the fitted minimum to be bracketed by the immediate neighbors of sampled minimum.
    j=int(np.argmin(e))
    if j==0 or j==len(e)-1 or not r[j-1]<x<r[j+1]:
        raise ValueError('Fitted minimum is not locally bracketed')
    return dict(re_angstrom=x, curvature_ha_a2=float(p.deriv(2)(x)),
                minimum_hartree=float(e.min()+p(x)),
                residual_mev=float(np.sqrt(np.mean((p(r)-(e-e.min()))**2))*HA_EV*1000),
                r_min=float(r[0]), r_max=float(r[-1]))

def frequency(mol, curvature):
    _,_,a,b,_=REFERENCE[mol]
    mu=a*b/(a+b)*1.66053906660e-27
    return math.sqrt(curvature*4.3597447222071e-18/1e-20/mu)/(2*math.pi*299792458*100)

def analyze(mol, method, basis, points):
    r,e=map(np.array,zip(*sorted(points)))
    row=dict(molecule=mol,method=method,basis=basis,n_points=len(r),sampled_min_angstrom=float(r[np.argmin(e)]),status='unavailable',reason='')
    try:
        a=fit_local(r,e,4,7)
        b=fit_local(r,e,3,5)
        c=fit_local(r,e,2,3)
    except ValueError as exc:
        row['reason']=str(exc)
        return row
    row.update(a,status='estimated',omega_cm1=frequency(mol,a['curvature_ha_a2']))
    row.update(re_cubic_angstrom=b['re_angstrom'],omega_cubic_cm1=frequency(mol,b['curvature_ha_a2']),
               re_quadratic_angstrom=c['re_angstrom'],omega_quadratic_cm1=frequency(mol,c['curvature_ha_a2']))
    re_ref, w_ref, *_=REFERENCE[mol]
    row.update(re_reference_angstrom=re_ref,omega_reference_cm1=w_ref,
               re_error_percent=100*(row['re_angstrom']/re_ref-1),omega_error_percent=100*(row['omega_cm1']/w_ref-1))
    return row

def read_runs(scf_runs, fci_runs):
    groups=defaultdict(dict); provenance=[]; protocols={}
    for kind, runs in [('scf',scf_runs),('fci',fci_runs)]:
        for run in runs:
            folder=ROOT/kind/run
            path=folder/('energies.csv' if kind=='scf' else 'fci.csv')
            mp=folder/'metadata.json'
            if not mp.is_file() or not path.is_file():
                raise ValueError(f'Missing campaign files: {folder}. Complete this run first.')
            meta=json.loads(mp.read_text(encoding='utf-8'))
            if kind=='fci' and (meta.get('status')!='completed' or meta.get('csv_sha256')!=digest(path)):
                raise ValueError(f'Incomplete FCI or hash mismatch: {run}')
            if kind=='scf':
                config=meta['configuration']; settings=config['settings']
                signature={k:settings[k] for k in ('grid_level','threads','conv_tol','conv_tol_grad','max_cycle','max_memory','guesses')}
                signature.update(code_sha256=config['code_sha256'],shared_sha256=config['shared_sha256'],software=config['software'])
                inventory={tuple(x) for x in config['case_inventory']}
            else:
                settings=meta['settings']; signature={k:meta[k] for k in ('code_sha256','pyscf','numpy','scipy','rhf_conv_tol','rhf_conv_tol_grad','fci_conv_tol')}
                signature['code_sha256']=fci_protocol_hash(signature['code_sha256'])
                inventory={(float(r),b) for r in settings['distances'] for b in settings['bases']}
            if kind in protocols and signature!=protocols[kind]:
                raise ValueError(f'Incompatible protocols: {run}')
            protocols[kind]=signature; seen=set()
            with path.open(newline='',encoding='utf-8-sig') as stream:
                for x in csv.DictReader(stream):
                    if x['status']!='converged': raise ValueError(f'Nonconverged record: {run}')
                    r=float(x['distance_angstrom']); basis=x['basis']
                    if kind=='scf':
                        mol=x['molecule']; method=x['method']; e=float(x['energy_hartree'])
                        q=int(x['charge']); spin=int(x['spin'])
                        key=(mol,x['atom_a'],x['atom_b'],q,spin,r,basis,method)
                        if mol not in REFERENCE or q!=0 or spin!=REFERENCE[mol][-1]: raise ValueError('Unexpected species or spin')
                        if settings.get('reverse'): raise ValueError('Reversed runs are not equilibrium inputs')
                    else:
                        mol='H2'; method='FCI'; e=float(x['fci_hartree']); key=(r,basis)
                    if key in seen or not math.isfinite(e) or not math.isfinite(r): raise ValueError('Duplicate or nonfinite record')
                    seen.add(key); group=groups[(mol,method,basis)]
                    if r in group and abs(group[r]-e)>1e-8: raise ValueError('Conflicting repeated geometry')
                    group.setdefault(r,e)
            if seen!=inventory: raise ValueError(f'Inventory mismatch: {run}')
            provenance.append(dict(run=run,kind=kind,source=str(path),sha256=digest(path),metadata_sha256=digest(mp),code_sha256=meta['code_sha256'] if kind=='fci' else config['code_sha256']))
    return groups,provenance

def write_csv(path,rows):
    fields=list(dict.fromkeys(k for row in rows for k in row))
    with path.open('x',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=fields); w.writeheader(); w.writerows(rows)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--scf-runs',nargs='+',required=True)
    p.add_argument('--fci-runs',nargs='*',default=[])
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args(); groups,provenance=read_runs(a.scf_runs,a.fci_runs)
    rows=[analyze(*k,list(v.items())) for k,v in sorted(groups.items())]
    a.output.mkdir(parents=True,exist_ok=False)
    write_csv(a.output/'equilibrium.csv',rows)
    write_csv(a.output/'curves.csv',[dict(molecule=k[0],method=k[1],basis=k[2],distance_angstrom=r,energy_hartree=e) for k,v in sorted(groups.items()) for r,e in sorted(v.items())])
    (a.output/'metadata.json').write_text(json.dumps(dict(sources=provenance,script_sha256=digest(Path(__file__)),references='Huber and Herzberg, NIST Chemistry WebBook; isotopic masses as in script',fit='quartic 7 points; cubic 5 and quadratic 3 for sensitivity; not analytic geometry optimization'),indent=2),encoding='utf-8')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    for mol in sorted({k[0] for k in groups}):
        fig,ax=plt.subplots(figsize=(6.6,4.2))
        for k,v in sorted(groups.items()):
            if k[0]!=mol:continue
            r,e=map(np.array,zip(*sorted(v.items())))
            ax.plot(r,(e-e.min())*HA_EV*1000,'o-',label=f'{k[1]} / {k[2]}',ms=3)
        ax.set(xlabel='Internuclear distance (Å)',ylabel='Energy relative to sampled minimum (meV)',title=mol)
        ax.legend(fontsize=8); fig.tight_layout()
        for ext in ('png','pdf'):fig.savefig(a.output/f'{mol}_equilibrium.{ext}',dpi=300)
        plt.close(fig)
    for x in rows: print(x['molecule'],x['method'],x['basis'],x['status'],x.get('re_angstrom'),x.get('omega_cm1'),x['reason'])
    print('Saved to',a.output)

if __name__=='__main__': main()
