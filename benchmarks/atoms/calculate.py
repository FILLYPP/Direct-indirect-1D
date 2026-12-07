"""Ground-state atomic HF/DFT benchmark (all-electron, nonrelativistic)."""
from __future__ import annotations

import argparse
import csv
import json
import math
import platform
import sys
from datetime import datetime, timezone
from itertools import product
from pathlib import Path

# Values are 2S for the spectroscopic ground terms, neutral and singly ionized.
ATOMS = {
    'H': (1, 1, 0), 'He': (2, 0, 1), 'Li': (3, 1, 0),
    'Be': (4, 0, 1), 'B': (5, 1, 0), 'C': (6, 2, 1),
    'N': (7, 3, 2), 'O': (8, 2, 3), 'F': (9, 1, 2),
    'Ne': (10, 0, 1), 'Na': (11, 1, 0), 'Mg': (12, 0, 1),
    'Al': (13, 1, 0), 'Si': (14, 2, 1), 'P': (15, 3, 2),
    'S': (16, 2, 3), 'Cl': (17, 1, 2), 'Ar': (18, 0, 1),
}
BASES = ('cc-pVDZ', 'cc-pVTZ', 'cc-pVQZ', 'cc-pV5Z')
METHODS = ('RHF', 'UHF', 'RKS_pbe', 'UKS_pbe', 'RKS_pbe0', 'UKS_pbe0',
           'RKS_b3lyp', 'UKS_b3lyp')
OUTPUT = Path(__file__).resolve().parent / 'outputs' / 'scf'
FIELDS = ('atom', 'charge', 'spin', 'basis', 'method', 'solver', 'guess',
          'stage', 'status', 'energy_hartree', 'energy_ev', 's2', 'target_s2',
          'spin_excess', 'message')


def ground_spin(atom, charge):
    if charge not in (0, 1):
        raise ValueError('Only neutral atoms and first cations are supported')
    z, neutral, cation = ATOMS[atom]
    spin = (neutral, cation)[charge]
    if not (0 <= spin <= z - charge and (z - charge - spin) % 2 == 0):
        raise ValueError('Inconsistent electron number and spin')
    return spin


def solver_name(method, spin):
    family = method.split('_', 1)[0]
    return {'RHF': 'ROHF' if spin else 'RHF',
            'RKS': 'ROKS' if spin else 'RKS', 'UHF': 'UHF', 'UKS': 'UKS'}[family]


def choose_result(rows):
    good = [r for r in rows if r['status'] == 'converged'
            and r['energy_hartree'] is not None and math.isfinite(r['energy_hartree'])]
    if good:
        return min(good, key=lambda r: r['energy_hartree'])
    return {**rows[-1], 'status': 'failed', 'energy_hartree': None, 'energy_ev': None,
            's2': None, 'spin_excess': None, 'message': 'No finite converged solution; see attempts.csv'}


def evaluate_case(atom, charge, basis, method, args, gto, scf, dft, hartree_ev):
    spin = ground_spin(atom, charge)
    solver = solver_name(method, spin)
    target = (spin / 2) * (spin / 2 + 1)
    base = dict(atom=atom, charge=charge, spin=spin, basis=basis, method=method,
                solver=solver, target_s2=target, energy_hartree=None, energy_ev=None,
                s2=None, spin_excess=None, message='')
    if ATOMS[atom][0] == charge:
        return [dict(base, solver='analytic', guess='none', stage='analytic',
                     status='converged', energy_hartree=0.0, energy_ev=0.0,
                     s2=0.0, spin_excess=0.0, message='Bare proton; no electrons')]
    rows = []
    def record(mf, guess, stage, error=None):
        row = dict(base, guess=guess, stage=stage, status='error' if error else 'not_converged')
        if error:
            row['message'] = str(error)
        else:
            e = float(mf.e_tot)
            if math.isfinite(e):
                row.update(energy_hartree=e, energy_ev=e * hartree_ev)
                if mf.converged:
                    row['status'] = 'converged'
            try:
                s2 = float(mf.spin_square()[0])
                if math.isfinite(s2):
                    row.update(s2=s2, spin_excess=s2-target)
            except Exception as exc:
                row['message'] = f'Spin diagnostic unavailable: {exc}'
        rows.append(row)
    for guess in args.guesses:
        try:
            mol = gto.M(atom=f'{atom} 0 0 0', basis=basis, charge=charge,
                        spin=spin, unit='Bohr', verbose=0)
            mf = getattr(dft if 'KS' in solver else scf, solver)(mol)
            if 'KS' in solver:
                mf.xc = method.split('_', 1)[1]
                mf.grids.level = args.grid_level
            mf.init_guess = guess
            mf.conv_tol = args.conv_tol
            mf.conv_tol_grad = args.conv_tol_grad
            mf.max_cycle = args.max_cycle
            mf.chkfile = None
            mf.kernel()
            record(mf, guess, 'scf')
        except Exception as exc:
            record(None, guess, 'scf', exc)
            continue
        if rows[-1]['status'] != 'converged' and mf.mo_coeff is not None:
            try:
                dm = mf.make_rdm1()
                newton = mf.newton()
                newton.max_cycle = args.max_cycle
                newton.kernel(dm0=dm)
                record(newton, guess, 'newton')
            except Exception as exc:
                record(None, guess, 'newton', exc)
    return rows


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--atoms', nargs='+', choices=ATOMS, default=['H', 'He', 'Li', 'C', 'O'])
    p.add_argument('--all-atoms', action='store_true')
    p.add_argument('--bases', nargs='+', choices=BASES, default=['cc-pVDZ'])
    p.add_argument('--methods', nargs='+', choices=METHODS, default=['RHF', 'UHF', 'RKS_pbe0', 'UKS_pbe0'])
    p.add_argument('--guesses', nargs='+', choices=['atom', 'minao', '1e'], default=['atom', 'minao'])
    p.add_argument('--grid-level', type=int, default=5)
    p.add_argument('--conv-tol', type=float, default=1e-10)
    p.add_argument('--conv-tol-grad', type=float, default=1e-6)
    p.add_argument('--max-cycle', type=int, default=150)
    p.add_argument('--threads', type=int, default=2)
    p.add_argument('--run-name', default=None)
    args = p.parse_args(argv)
    if args.all_atoms:
        args.atoms = list(ATOMS)
    for key in ('atoms', 'bases', 'methods', 'guesses'):
        setattr(args, key, list(dict.fromkeys(getattr(args, key))))
    if (not 0 <= args.grid_level <= 9 or args.threads < 1 or args.max_cycle < 1
            or not all(math.isfinite(x) and x > 0 for x in (args.conv_tol, args.conv_tol_grad))):
        p.error('Invalid numerical settings')
    if args.run_name is not None and (not args.run_name or not all(c.isascii() and (c.isalnum() or c in '_-') for c in args.run_name)):
        p.error('Run name must contain ASCII letters, numbers, underscores or hyphens')
    return args


def main(argv=None):
    args = parse_args(argv)
    import numpy
    import scipy
    from scipy.constants import physical_constants
    import pyscf
    from pyscf import gto, scf, dft, lib
    lib.num_threads(args.threads)
    hartree_ev = physical_constants['Hartree energy in eV'][0]
    run_name = args.run_name or datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
    out = OUTPUT / run_name
    out.mkdir(parents=True, exist_ok=False)
    metadata = dict(settings=vars(args), python=sys.version, platform=platform.platform(),
                    pyscf=pyscf.__version__, numpy=numpy.__version__, scipy=scipy.__version__,
                    hartree_to_ev=hartree_ev, started_utc=datetime.now(timezone.utc).isoformat())
    (out / 'metadata.json').write_text(json.dumps(metadata, indent=2), encoding='utf-8')
    cases = list(product(args.atoms, (0, 1), args.bases, args.methods))
    failures = 0
    with (out/'attempts.csv').open('w', newline='', encoding='utf-8') as af, (out/'energies.csv').open('w', newline='', encoding='utf-8') as ef:
        attempts, energies = csv.DictWriter(af, fieldnames=FIELDS), csv.DictWriter(ef, fieldnames=FIELDS)
        attempts.writeheader(); energies.writeheader()
        for i, case in enumerate(cases, 1):
            rows = evaluate_case(*case, args, gto, scf, dft, hartree_ev)
            best = choose_result(rows)
            attempts.writerows(rows); energies.writerow(best)
            af.flush(); ef.flush()
            failures += best['status'] != 'converged'
            print(f'[{i}/{len(cases)}] {case} {best["solver"]}: {best["status"]}, E={best["energy_hartree"]}, S2={best["s2"]}', flush=True)
    print(f'Saved to {out}; failed cases: {failures}/{len(cases)}')
    return int(failures > 0)


if __name__ == '__main__':
    sys.exit(main())
