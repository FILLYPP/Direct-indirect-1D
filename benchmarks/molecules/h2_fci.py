"""Singlet full-CI reference for neutral H2, all orbitals, finite Gaussian basis."""
from __future__ import annotations
import argparse
import csv
import hashlib
import json
import math
import platform
import sys
import time
from pathlib import Path

import numpy as np

OUTPUT = Path(__file__).resolve().parent / 'outputs' / 'fci'
BASES = ('cc-pVDZ', 'cc-pVTZ', 'cc-pVQZ')
FIELDS = ('distance_angstrom', 'basis', 'status', 'norb', 'rhf_hartree',
          'fci_hartree', 'correlation_hartree', 's2', 'ci_residual_hartree',
          'occupation_1', 'occupation_2', 'occupation_sum',
          'occupations_json', 'seconds', 'message', 'ci_solver', 'initial_ci_failure')

def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--run-name', required=True)
    p.add_argument('--distances', nargs='+', type=float, required=True)
    p.add_argument('--bases', nargs='+', choices=BASES, default=['cc-pVDZ'])
    p.add_argument('--threads', type=int, default=2)
    p.add_argument('--max-memory', type=int, default=3000)
    a = p.parse_args(argv)
    if not a.run_name or not all(c.isascii() and (c.isalnum() or c in '-_') for c in a.run_name):
        p.error('Invalid run name')
    if any(not math.isfinite(r) or r <= 0 for r in a.distances) or min(a.threads, a.max_memory) < 1:
        p.error('Invalid distances or resource settings')
    a.distances = list(dict.fromkeys(a.distances))
    a.bases = list(dict.fromkeys(a.bases))
    return a

def natural_occupations(dm):
    dm = np.asarray(dm, dtype=float)
    if dm.ndim != 2 or dm.shape[0] != dm.shape[1] or dm.shape[0] < 2 or not np.isfinite(dm).all():
        raise ValueError('Invalid one-particle density matrix')
    if not np.allclose(dm, dm.T, atol=1e-8, rtol=0):
        raise ValueError('Non-Hermitian density matrix')
    occ = np.linalg.eigvalsh((dm + dm.T)/2)[::-1]
    if abs(occ.sum()-2) > 1e-7 or occ.min() < -1e-7 or occ.max() > 2+1e-7:
        raise ValueError('Invalid natural occupations for two electrons')
    return occ

def validate_state(ehf, eci, s2, residual):
    if not all(math.isfinite(v) for v in (ehf, eci, s2, residual)):
        raise ValueError('Nonfinite electronic diagnostics')
    if eci > ehf + 1e-8:
        raise ValueError('FCI violates the RHF variational upper bound')
    if abs(s2) > 1e-7 or not 0 <= residual <= 1e-7:
        raise ValueError(f'FCI validation failed: S2={s2:.16g}, residual={residual:.16g} Ha')

def dense_singlet(h1, eri4, memory=3000):
    """Lowest eigenpair in the symmetric spatial sector for TWO electrons.

    Chemists' integrals eri4[i,k,j,l] = (ik|jl). Pair states are
    (|ij>+|ji>)/sqrt(2*(1+delta_ij)), i<=j. No orbital truncation.
    """
    from scipy.linalg import eigh
    n = h1.shape[0]
    k, l = np.triu_indices(n)
    dim = len(k)
    # Conservative estimate for this routine (not a process-wide memory cap).
    if 8*(n**4 + 6*dim**2) > memory*1e6:
        raise ValueError('Dense singlet fallback exceeds estimated memory budget')
    norm = np.sqrt(1. + (k==l))
    H = np.empty((dim,dim))
    for a,(i,j) in enumerate(zip(k,l)):
        direct = h1[i,k]*(j==l) + h1[j,l]*(i==k) + eri4[i,k,j,l]
        exchange = h1[i,l]*(j==k) + h1[j,k]*(i==l) + eri4[i,l,j,k]
        H[a] = (direct+exchange)/(norm[a]*norm)
    if not np.isfinite(H).all() or not np.allclose(H,H.T,atol=1e-10,rtol=0):
        raise ValueError('Non-Hermitian or nonfinite singlet Hamiltonian')
    e, v = eigh(H, subset_by_index=[0,0], driver='evr')
    ci = np.zeros((n,n))
    ci[k,l] = v[:,0] / np.sqrt(2./(1.+(k==l)))
    ci[l,k] = ci[k,l]
    return float(e[0]), ci


def solve_validated(solver, h1, eri, n, ehf, enuc, memory, spin_square, restore):
    ne = (1,1)
    h2 = solver.absorb_h1e(h1, eri, n, ne, .5)
    def check(e, ci):
        e = float(e)
        ci = np.asarray(ci)
        if ci.shape != (n,n) or not np.isfinite(ci).all() or abs(np.linalg.norm(ci)-1) > 1e-8:
            raise ValueError('CI shape, finiteness or normalization failed')
        residual = float(np.linalg.norm(solver.contract_2e(h2, ci, n, ne) - (e-enuc)*ci))
        s2 = float(spin_square(ci, n, ne)[0])
        validate_state(ehf, e, s2, residual)
        return e, ci, s2, residual
    try:
        e, ci = solver.kernel(h1, eri, n, ne, ecore=enuc)
        return (*check(e,ci), 'direct_spin0', '')
    except (ValueError, RuntimeError) as exc:
        initial_failure = str(exc)
    # Exact diagonalization of the full singlet block, not a relaxation
    # of the residual or spin criteria. Check the new eigenpair independently.
    try:
        dim = n*(n+1)//2
        if 8*(n**4 + 6*dim**2) > memory*1e6:
            raise ValueError('Dense singlet fallback exceeds estimated memory budget')
        e, ci = dense_singlet(h1, restore(1,eri,n), memory)
        return (*check(e+enuc,ci), 'dense_singlet', initial_failure)
    except (ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
        raise ValueError(f'Initial CI: {initial_failure}; dense fallback: {exc}') from exc


def calculate(r, basis, threads=2, memory=3000):
    from pyscf import ao2mo, fci, gto, scf, lib
    lib.num_threads(threads)
    mol = gto.M(atom=[('H',(0,0,0)),('H',(0,0,r))], basis=basis,
                unit='Angstrom', charge=0, spin=0, verbose=0, max_memory=memory)
    mf = scf.RHF(mol)
    mf.conv_tol = 1e-10
    mf.conv_tol_grad = 1e-6
    mf.max_cycle = 150
    mf.init_guess = 'atom'
    mf.chkfile = None
    ehf = float(mf.kernel())
    if not mf.converged:
        raise ValueError('RHF did not converge')
    c = mf.mo_coeff
    n = c.shape[1]
    if n != mol.nao_nr() or not np.allclose(c.T @ mf.get_ovlp() @ c, np.eye(n), atol=1e-7, rtol=0):
        raise ValueError('Incomplete or nonorthonormal orbital space')
    h1 = c.T @ mf.get_hcore() @ c
    eri = ao2mo.kernel(mol, c)
    solver = fci.direct_spin0.FCISolver(mol)
    solver.spin = 0
    solver.conv_tol = 1e-12
    solver.max_cycle = 200
    solver.max_memory = memory
    solver.threads = threads
    ne = (1,1)
    enuc = mol.energy_nuc()
    e, ci, s2, residual, ci_solver, initial_failure = solve_validated(
        solver,h1,eri,n,ehf,enuc,memory,fci.spin_op.spin_square,ao2mo.restore)
    occ = natural_occupations(solver.make_rdm1(ci, n, ne))
    return dict(norb=n, rhf_hartree=ehf, fci_hartree=e,
                correlation_hartree=e-ehf, s2=s2, ci_residual_hartree=residual,
                occupation_1=float(occ[0]), occupation_2=float(occ[1]),
                occupation_sum=float(occ.sum()), occupations_json=json.dumps(occ.tolist()),
                ci_solver=ci_solver, initial_ci_failure=initial_failure)

def main(argv=None):
    a = parse_args(argv)
    import pyscf, scipy
    out = OUTPUT / a.run_name
    out.mkdir(parents=True, exist_ok=False)
    settings = vars(a)
    meta = dict(settings=settings, python=sys.version, platform=platform.platform(),
                pyscf=pyscf.__version__, numpy=np.__version__, scipy=scipy.__version__,
                code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                method='FCI singlet; all spatial orbitals; fixed nuclei; nonrelativistic',
                rhf_conv_tol=1e-10, rhf_conv_tol_grad=1e-6, fci_conv_tol=1e-12,
                ci_residual_tol=1e-7, ci_fallback='full dense symmetric spatial singlet block; unchanged validation', status='running')
    mp = out / 'metadata.json'
    mp.write_text(json.dumps(meta, indent=2), encoding='utf-8')
    failures = 0
    total = len(a.distances)*len(a.bases)
    with (out/'fci.csv').open('x', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=FIELDS)
        writer.writeheader()
        i = 0
        for basis in a.bases:
            for r in a.distances:
                i += 1
                t = time.perf_counter()
                row = dict(distance_angstrom=r, basis=basis, status='converged', message='')
                try:
                    row.update(calculate(r,basis,a.threads,a.max_memory))
                except Exception as exc:
                    failures += 1
                    row.update(status='failed', message=str(exc))
                row['seconds'] = time.perf_counter()-t
                writer.writerow(row)
                stream.flush()
                print(f'[{i}/{total}] {basis} R={r:g} A: {row["status"]} E_FCI={row.get("fci_hartree")} S2={row.get("s2")} n1={row.get("occupation_1")} n2={row.get("occupation_2")} solver={row.get("ci_solver")} residual={row.get("ci_residual_hartree")} initial_failure={row.get("initial_ci_failure", "")} {row["message"]}', flush=True)
    meta.update(status='completed' if failures == 0 else 'completed_with_failures', n_cases=total, failures=failures,
                csv_sha256=hashlib.sha256((out/'fci.csv').read_bytes()).hexdigest())
    mp.write_text(json.dumps(meta,indent=2),encoding='utf-8')
    print(f'Saved to {out}; failed cases: {failures}/{total}')
    return int(failures != 0)

if __name__ == '__main__':
    sys.exit(main())
