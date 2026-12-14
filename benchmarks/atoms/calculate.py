"""Ground-state atomic HF/DFT benchmark (all-electron, nonrelativistic)."""
from __future__ import annotations

import argparse
import csv
import hashlib
import os
import tempfile
import time
from contextlib import contextmanager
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
    p.add_argument('--resume', action='store_true', help='Resume a checkpoint-enabled run with identical settings')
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
    if args.resume and args.run_name is None:
        p.error('--resume requires --run-name')
    return args


CHECKPOINT_VERSION = 1
CASE_FIELDS = ('atom', 'charge', 'basis', 'method')


def atomic_write(path, writer):
    """Publish a complete file or leave its previous version untouched."""
    path = Path(path)
    tmp = None
    try:
        with tempfile.NamedTemporaryFile(mode='w', encoding='utf-8', newline='',
                                         dir=path.parent, delete=False) as handle:
            tmp = Path(handle.name)
            writer(handle)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(tmp, path)
    finally:
        if tmp is not None:
            tmp.unlink(missing_ok=True)


def write_json(path, value):
    atomic_write(path, lambda f: json.dump(value, f, indent=2, allow_nan=False))


def write_csv(path, fields, rows):
    def writer(f):
        csv_writer = csv.DictWriter(f, fieldnames=fields, lineterminator='\n')
        csv_writer.writeheader()
        csv_writer.writerows(rows)
    atomic_write(path, writer)


@contextmanager
def run_lock(out):
    """Prevent two processes from updating a run; OS releases lock on exit."""
    with (out / '.run.lock').open('a+b') as f:
        if f.seek(0, os.SEEK_END) == 0:
            f.write(b'0')
            f.flush()
        f.seek(0)
        if os.name == 'nt':
            import msvcrt
            try:
                msvcrt.locking(f.fileno(), msvcrt.LK_NBLCK, 1)
            except OSError as exc:
                raise RuntimeError('Run is locked by another process') from exc
            try:
                yield
            finally:
                f.seek(0)
                msvcrt.locking(f.fileno(), msvcrt.LK_UNLCK, 1)
        else:
            import fcntl
            try:
                fcntl.flock(f.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
            except OSError as exc:
                raise RuntimeError('Run is locked by another process') from exc
            try:
                yield
            finally:
                fcntl.flock(f.fileno(), fcntl.LOCK_UN)


def configuration(args, versions):
    settings = {k: v for k, v in vars(args).items() if k not in ('resume', 'run_name', 'all_atoms')}
    # Normalize line endings so Windows and Linux checkouts of the same code agree.
    source = Path(__file__).read_text(encoding='utf-8').encode('utf-8')
    payload = dict(checkpoint_version=CHECKPOINT_VERSION, settings=settings,
                   software=versions, code_sha256=hashlib.sha256(source).hexdigest())
    raw = json.dumps(payload, sort_keys=True, separators=(',', ':'), allow_nan=False).encode('utf-8')
    return payload, hashlib.sha256(raw).hexdigest()


def init_checkpoint(out, payload, fingerprint, resume):
    metadata_path = out / 'metadata.json'
    checkpoint_dir = out / 'checkpoints'
    if resume:
        if not metadata_path.is_file() or not checkpoint_dir.is_dir():
            raise ValueError('No checkpoint-enabled run found. Keep legacy CSV files; use a new run name.')
        metadata = json.loads(metadata_path.read_text(encoding='utf-8'))
        if metadata.get('configuration_id') != fingerprint or metadata.get('configuration') != payload:
            raise ValueError('Resume refused: settings, software or code differ from the original run.')
    else:
        checkpoint_dir.mkdir()
        write_json(metadata_path, dict(configuration_id=fingerprint, configuration=payload,
                                       settings=payload['settings'], **payload['software'],
                                       started_utc=datetime.now(timezone.utc).isoformat()))
    return checkpoint_dir


def load_checkpoints(checkpoint_dir, cases, fingerprint):
    saved = {}
    for path in sorted(checkpoint_dir.glob('case_*.json')):
        data = json.loads(path.read_text(encoding='utf-8'))
        i = data.get('index')
        if (type(i) is not int or not 0 <= i < len(cases) or i in saved
                or path.name != f'case_{i:06d}.json'
                or data.get('configuration_id') != fingerprint
                or data.get('case') != list(cases[i])):
            raise ValueError(f'Invalid checkpoint identity: {path}')
        rows = data.get('rows')
        elapsed = data.get('elapsed_seconds')
        if (not isinstance(rows, list) or not rows
                or not isinstance(elapsed, (int, float)) or not math.isfinite(elapsed) or elapsed < 0
                or any(not isinstance(r, dict) or set(r) != set(FIELDS)
                       or tuple(r[k] for k in CASE_FIELDS) != cases[i] for r in rows)):
            raise ValueError(f'Invalid checkpoint contents: {path}')
        saved[i] = data
    return saved


def export_results(out, saved):
    ordered = [saved[i] for i in sorted(saved)]
    best = [choose_result(d['rows']) for d in ordered]
    write_csv(out / 'energies.csv', FIELDS, best)
    write_csv(out / 'attempts.csv', FIELDS, (r for d in ordered for r in d['rows']))
    write_csv(out / 'timing.csv', (*CASE_FIELDS, 'elapsed_seconds', 'status'),
              (dict(zip(CASE_FIELDS, d['case']), elapsed_seconds=d['elapsed_seconds'], status=b['status'])
               for d, b in zip(ordered, best)))


def run_cases(out, checkpoint_dir, cases, fingerprint, evaluate):
    saved = load_checkpoints(checkpoint_dir, cases, fingerprint)
    # CSVs are derived views, rebuilt even if a prior process stopped during export.
    export_results(out, saved)
    print(f'Recovered {len(saved)}/{len(cases)} finalized cases', flush=True)
    for i, case in enumerate(cases):
        if i in saved:
            continue
        start = time.perf_counter()
        rows = evaluate(*case)
        best = choose_result(rows)
        elapsed = time.perf_counter() - start
        data = dict(index=i, case=list(case), configuration_id=fingerprint,
                    elapsed_seconds=elapsed, rows=rows)
        write_json(checkpoint_dir / f'case_{i:06d}.json', data)
        saved[i] = data
        export_results(out, saved)
        print(f'[{len(saved)}/{len(cases)}] {case} {best["solver"]}: {best["status"]}, '
              f'E={best["energy_hartree"]}, S2={best["s2"]}, {elapsed:.2f}s', flush=True)
    failures = sum(choose_result(d['rows'])['status'] != 'converged' for d in saved.values())
    print(f'Saved to {out}; failed cases: {failures}/{len(cases)}', flush=True)
    return int(failures > 0)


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
    versions = dict(python=sys.version, platform=platform.platform(), pyscf=pyscf.__version__,
                    numpy=numpy.__version__, scipy=scipy.__version__, hartree_to_ev=hartree_ev)
    payload, fingerprint = configuration(args, versions)
    cases = list(product(args.atoms, (0, 1), args.bases, args.methods))
    try:
        if args.resume:
            if not out.is_dir():
                raise ValueError(f'Run not found: {out}')
        else:
            out.mkdir(parents=True, exist_ok=False)
        with run_lock(out):
            checkpoint_dir = init_checkpoint(out, payload, fingerprint, args.resume)
            return run_cases(out, checkpoint_dir, cases, fingerprint,
                             lambda *case: evaluate_case(*case, args, gto, scf, dft, hartree_ev))
    except KeyboardInterrupt:
        print(f'\nInterrupted. Finalized checkpoints preserved in {out}. '
              'Repeat the same command with --resume; the active case may need to be repeated.', file=sys.stderr)
        return 130
    except FileExistsError:
        print(f'Run already exists: {out}. Use --resume for a checkpoint-enabled run or choose a new name.', file=sys.stderr)
        return 2
    except (ValueError, RuntimeError, OSError) as exc:
        print(f'Run stopped: {exc}', file=sys.stderr)
        return 2


if __name__ == '__main__':
    sys.exit(main())
