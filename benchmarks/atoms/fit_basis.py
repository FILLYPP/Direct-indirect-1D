"""Screen exponential CBS estimates from a single modern atomic SCF run.

No archived data are used implicitly. All energies are in Hartree.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

BASES = {'cc-pVDZ': 2, 'cc-pVTZ': 3, 'cc-pVQZ': 4, 'cc-pV5Z': 5}
KEYS = ['atom', 'charge', 'spin', 'method']
REQUIRED = KEYS + ['basis', 'solver', 'status', 'energy_hartree']
FIELDS = KEYS + ['solver', 'n_valid', 'missing_bases', 'largest_basis',
                 'energy_largest_hartree', 'status', 'reason', 'energy_cbs_hartree',
                 'candidate_all_hartree', 'candidate_tail_hartree', 'decay_all',
                 'decay_tail', 'rmse_all_hartree', 'tail_sensitivity_hartree',
                 'correction_hartree', 'last_step_hartree',
                 'exact_reference_hartree', 'largest_abs_error_hartree',
                 'candidate_all_abs_error_hartree', 'candidate_tail_abs_error_hartree']
B_MIN, B_MAX = 0.1, 5.0
# Independent absolute allowance for numerical roundoff in the exact HF bound.
EXACT_BOUND_TOL = 1e-8


def exact_one_electron_hf(atom, charge, spin, method, solver):
    """Exact nonrelativistic, infinite-nuclear-mass Coulomb ground energy.

    Only for one-electron all-electron HF systems in this workflow. Approximate
    density functionals are deliberately excluded from this variational check.
    """
    if spin != 1 or method not in ('RHF', 'UHF') or solver not in ('ROHF', 'UHF'):
        return None
    z = {('H', 0): 1, ('He', 1): 2}.get((atom, charge))
    return -0.5*z*z if z is not None else None


def exponential_fit(x, y):
    """Constrained nonlinear least squares, scaled to basis energy differences."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    scale = float(np.ptp(y))
    if scale <= 0:
        raise ValueError('Flat data do not identify an exponential decay')
    origin = y[-1]
    t = x - x[0]
    z = (y - origin) / scale

    def residual(p):
        c, a, b = p
        return c + a * np.exp(-b * t) - z

    # c <= 0 anchors the asymptote below the largest-basis energy.
    # Multiple starting decay constants reduce sensitivity to initialization.
    results = [least_squares(residual, [-0.1, 1.1, b],
                             bounds=([-np.inf, 0.0, B_MIN], [0.0, np.inf, B_MAX]),
                             ftol=1e-12, xtol=1e-12, gtol=1e-12, max_nfev=2000)
               for b in (0.3, 1.0, 2.5)]
    good = [r for r in results if r.success and np.isfinite(r.x).all()]
    if not good:
        raise ValueError('Optimizer failed')
    best = min(good, key=lambda r: np.dot(r.fun, r.fun))
    c, a, b = best.x
    return dict(energy=float(origin + scale*c), decay=float(b),
                rmse=float(scale*np.sqrt(np.mean(best.fun**2))))


def evaluate_series(group, rmse_tol=1e-4, sensitivity_tol=1e-3,
                    monotonic_tol=1e-8, max_correction_ratio=5.0):
    row = {k: None for k in FIELDS}
    row.update({k: group.iloc[0][k] for k in KEYS})
    valid = group[(group.status == 'converged') & np.isfinite(group.energy_hartree)].copy()
    valid = valid.sort_values('cardinal')
    missing = [b for b in BASES if b not in set(valid.basis)]
    row.update(n_valid=len(valid), missing_bases=';'.join(missing))
    if len(valid):
        row.update(largest_basis=valid.iloc[-1].basis,
                   energy_largest_hartree=float(valid.iloc[-1].energy_hartree))
    solvers = set(valid.solver)
    if len(solvers) == 1:
        row['solver'] = next(iter(solvers))

    def stop(status, reason):
        row.update(status=status, reason=reason)
        return row

    # The bare proton has no electrons and needs no basis extrapolation.
    if row['atom'] == 'H' and row['charge'] == 1 and row['spin'] == 0 and len(valid):
        if solvers != {'analytic'} or not (valid.energy_hartree == 0.0).all():
            return stop('rejected', 'Inconsistent analytic proton data')
        row.update(energy_cbs_hartree=0.0, correction_hartree=0.0)
        return stop('analytic', 'Bare proton; exact zero independent of basis')
    exact = exact_one_electron_hf(row['atom'], row['charge'], row['spin'],
                                  row['method'], row['solver'])
    if exact is not None:
        row.update(exact_reference_hartree=exact,
                   largest_abs_error_hartree=abs(row['energy_largest_hartree']-exact))
        if (valid.energy_hartree < exact-EXACT_BOUND_TOL).any():
            return stop('rejected', 'Finite-basis HF energy below exact one-electron bound; review input')
    if missing:
        return stop('insufficient_data', 'Requires converged DZ, TZ, QZ and 5Z')
    if len(solvers) != 1 or 'analytic' in solvers:
        return stop('rejected', 'Inconsistent solver labels across bases')
    x = valid.cardinal.to_numpy(float)
    y = valid.energy_hartree.to_numpy(float)
    delta = np.diff(y)
    row['last_step_hartree'] = float(y[-2] - y[-1])
    if np.any(delta > monotonic_tol):
        return stop('rejected', 'Nonmonotonic energy sequence; review SCF states or numerical settings')
    if np.ptp(y) <= monotonic_tol or y[-2] - y[-1] <= monotonic_tol:
        return stop('rejected', 'Unresolved tail decay; use finite-basis result')
    try:
        full = exponential_fit(x, y)
        tail = exponential_fit(x[1:], y[1:])
    except (ValueError, RuntimeError, FloatingPointError) as exc:
        return stop('rejected', str(exc))
    sensitivity = abs(full['energy'] - tail['energy'])
    correction = float(y[-1] - tail['energy'])
    row.update(candidate_all_hartree=full['energy'], candidate_tail_hartree=tail['energy'],
               decay_all=full['decay'], decay_tail=tail['decay'],
               rmse_all_hartree=full['rmse'], tail_sensitivity_hartree=sensitivity,
               correction_hartree=correction)
    if exact is not None:
        row.update(candidate_all_abs_error_hartree=abs(full['energy']-exact),
                   candidate_tail_abs_error_hartree=abs(tail['energy']-exact))
        if min(full['energy'], tail['energy']) < exact-EXACT_BOUND_TOL:
            return stop('rejected', 'CBS candidate below exact one-electron HF ground energy')
        # A numerically screened estimate is not useful for this known system
        # if it fails to improve on the largest finite-basis energy.
        if row['candidate_tail_abs_error_hartree'] >= row['largest_abs_error_hartree']:
            return stop('rejected', 'CBS tail does not improve on largest basis against exact reference')
    if any(b <= B_MIN+1e-5 or b >= B_MAX-1e-5 for b in (full['decay'], tail['decay'])):
        return stop('rejected', 'Decay parameter reached screening bound')
    if full['rmse'] > rmse_tol:
        return stop('rejected', 'Four-point fit residual exceeds tolerance')
    if sensitivity > sensitivity_tol:
        return stop('rejected', 'CBS estimate sensitive to removing DZ')
    if any(y[-1]-f['energy'] > max_correction_ratio*row['last_step_hartree'] for f in (full, tail)):
        return stop('rejected', 'Extrapolation correction too large relative to final basis step')
    row['energy_cbs_hartree'] = tail['energy']
    return stop('accepted', 'Passed provisional numerical screening; not a validated physical limit')


def analyze(data, **settings):
    missing = set(REQUIRED) - set(data.columns)
    if missing:
        raise ValueError(f'Missing modern SCF columns: {sorted(missing)}')
    if data.empty:
        raise ValueError('No SCF results recorded')
    data = data.copy()
    if data[KEYS + ['basis', 'solver', 'status']].isna().any().any():
        raise ValueError('Missing SCF identifiers')
    if not data.basis.isin(BASES).all():
        raise ValueError('Unsupported basis; use only the cc-pVXZ family, X=2–5')
    if data.duplicated(['atom', 'charge', 'basis', 'method']).any():
        raise ValueError('Duplicate atom/charge/basis/method; do not combine incompatible runs')
    for k in ('charge', 'spin'):
        data[k] = pd.to_numeric(data[k], errors='raise')
        if not np.isfinite(data[k]).all() or not (data[k] % 1 == 0).all():
            raise ValueError(f'Invalid {k}')
        data[k] = data[k].astype(int)
    if not data.charge.isin([0, 1]).all() or (data.spin < 0).any():
        raise ValueError('Only neutral and first cation, nonnegative spin')
    if (data.groupby(['atom', 'charge', 'method']).spin.nunique() > 1).any():
        raise ValueError('Different spin sectors within a basis sequence')
    data['energy_hartree'] = pd.to_numeric(data.energy_hartree, errors='coerce')
    data['cardinal'] = data.basis.map(BASES)
    rows = [evaluate_series(g, **settings) for _, g in data.groupby(KEYS, sort=True)]
    return pd.DataFrame(rows, columns=FIELDS)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input', required=True, type=Path, help='One modern SCF energies.csv')
    p.add_argument('--output', type=Path, help='New results directory (default: cbs beside input)')
    p.add_argument('--rmse-tol', type=float, default=1e-4)
    p.add_argument('--sensitivity-tol', type=float, default=1e-3)
    p.add_argument('--monotonic-tol', type=float, default=1e-8)
    p.add_argument('--max-correction-ratio', type=float, default=5.0)
    args = p.parse_args(argv)
    settings = {k: getattr(args, k) for k in ('rmse_tol', 'sensitivity_tol', 'monotonic_tol', 'max_correction_ratio')}
    if not all(np.isfinite(v) and v > 0 for v in settings.values()):
        p.error('Screening thresholds must be finite and positive')
    src = args.input.resolve()
    out = (args.output or src.parent/'cbs').resolve()
    if out == src.parent or out.exists():
        p.error('Choose a new output directory; existing results are never overwritten')
    data = pd.read_csv(src)
    result = analyze(data, **settings)
    metadata = src.parent/'metadata.json'
    provenance = dict(input=str(src), input_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),
                      source_metadata=json.loads(metadata.read_text(encoding='utf-8')) if metadata.is_file() else None,
                      settings=settings, decay_bounds=[B_MIN, B_MAX],
                      fit_source='TZ/QZ/5Z, screened against DZ/TZ/QZ/5Z', units='Hartree',
                      exact_bound_tol_hartree=EXACT_BOUND_TOL,
                      exact_reference_scope='All-electron one-electron HF: H and He+',
                      warning='Numerical screening only; convergence, state stability and model accuracy need independent validation')
    out.mkdir(parents=True, exist_ok=False)
    result.to_csv(out/'fits.csv', index=False)
    (out/'metadata.json').write_text(json.dumps(provenance, indent=2), encoding='utf-8')
    print(result[KEYS+['status', 'energy_largest_hartree', 'energy_cbs_hartree', 'reason']].to_string(index=False))
    print(result.status.value_counts().to_string())
    print(f'Saved to {out}')


if __name__ == '__main__':
    main()
