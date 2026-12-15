"""First ionization via Delta-SCF from one modern SCF run (Hartree to eV)."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.constants import physical_constants

from calculate import ATOMS, BASES, METHODS, ground_spin, solver_name

HARTREE_EV = physical_constants['Hartree energy in eV'][0]
SCF_FIELDS = ['atom', 'charge', 'spin', 'basis', 'method', 'solver', 'status', 'energy_hartree']
CBS_FIELDS = ['atom', 'charge', 'spin', 'method', 'solver', 'status', 'energy_cbs_hartree']
FIELDS = ['atom', 'method', 'estimate', 'basis', 'status', 'reason', 'neutral_spin', 'cation_spin',
          'neutral_solver', 'cation_solver', 'neutral_energy_hartree', 'cation_energy_hartree',
          'ionization_hartree', 'ionization_ev']


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def validate(data, cbs=False):
    required = CBS_FIELDS if cbs else SCF_FIELDS
    missing = set(required) - set(data.columns)
    if missing or data.empty:
        raise ValueError(f'Empty input or missing columns: {sorted(missing)}')
    data = data.copy()
    identifiers = ['atom', 'charge', 'spin', 'method', 'status'] + ([] if cbs else ['basis'])
    if data[identifiers].isna().any().any():
        raise ValueError('Missing state identifiers')
    for col in ('charge', 'spin'):
        values = pd.to_numeric(data[col], errors='raise')
        if not np.isfinite(values).all() or not (values % 1 == 0).all():
            raise ValueError(f'Invalid {col}')
        data[col] = values.astype(int)
    if not data.atom.isin(ATOMS).all() or not data.method.isin(METHODS).all() or not data.charge.isin([0, 1]).all():
        raise ValueError('Unsupported atom, method or charge')
    if not cbs and not data.basis.isin(BASES).all():
        raise ValueError('Unsupported basis')
    key = ['atom', 'method', 'charge'] + ([] if cbs else ['basis'])
    if data.duplicated(key).any():
        raise ValueError('Duplicate state; use a single SCF run')
    energy = 'energy_cbs_hartree' if cbs else 'energy_hartree'
    data[energy] = pd.to_numeric(data[energy], errors='coerce')
    allowed = {'accepted', 'analytic', 'rejected', 'insufficient_data'} if cbs else {'converged', 'failed'}
    if not data.status.isin(allowed).all():
        raise ValueError('Unknown state status')
    for row in data.itertuples(index=False):
        if row.spin != ground_spin(row.atom, row.charge):
            raise ValueError(f'Unexpected ground-state spin for {row.atom}, charge {row.charge}')
        proton = row.atom == 'H' and row.charge == 1
        usable = row.status in ({'accepted', 'analytic'} if cbs else {'converged'})
        if usable:
            expected = 'analytic' if proton else solver_name(row.method, row.spin)
            if row.solver != expected or not np.isfinite(getattr(row, energy)):
                raise ValueError('Invalid solver or nonfinite energy for usable state')
            if proton and (getattr(row, energy) != 0 or (cbs and row.status != 'analytic')):
                raise ValueError('Invalid analytic proton')
            if cbs and not proton and row.status != 'accepted':
                raise ValueError('Analytic CBS status only supported for bare proton')
    return data


def analyze(scf, fits=None, hartree_ev=HARTREE_EV):
    if not np.isfinite(hartree_ev) or hartree_ev <= 0:
        raise ValueError('Invalid Hartree conversion')
    scf = validate(scf)
    lookup = {(r.atom, r.method, r.basis, r.charge): r for r in scf.itertuples(index=False)}
    pairs = sorted({(r.atom, r.method) for r in scf.itertuples(index=False)}, key=lambda p: (ATOMS[p[0]][0], p[1]))
    observed = [b for b in BASES if b in set(scf.basis)]
    cbs_lookup = {}
    if fits is not None:
        fits = validate(fits, cbs=True)
        cbs_lookup = {(r.atom, r.method, r.charge): r for r in fits.itertuples(index=False)}
        if set(cbs_lookup) != {(r.atom, r.method, r.charge) for r in scf.itertuples(index=False)}:
            raise ValueError('CBS state identifiers do not match SCF input')
        # Do not accept a CBS claim without the corresponding four converged inputs.
        for (a, m, q), r in cbs_lookup.items():
            if r.status == 'accepted' and any((a,m,b,q) not in lookup or lookup[a,m,b,q].status != 'converged' for b in BASES):
                raise ValueError('Accepted CBS lacks four converged bases')
            if r.status == 'analytic' and not any((a,m,b,q) in lookup and lookup[a,m,b,q].status == 'converged' for b in BASES):
                raise ValueError('Analytic CBS lacks a converged source state')
    rows = []
    def pair(atom, method, estimate, basis, neutral, cation, cbs=False):
        row = dict.fromkeys(FIELDS)
        row.update(atom=atom, method=method, estimate=estimate, basis=basis)
        allowed = {'accepted', 'analytic'} if cbs else {'converged'}
        energy = 'energy_cbs_hartree' if cbs else 'energy_hartree'
        issues = []
        for prefix, state in [('neutral', neutral), ('cation', cation)]:
            if state is None:
                issues.append(f'{prefix}: missing')
                continue
            row[prefix+'_spin'] = state.spin
            row[prefix+'_solver'] = state.solver
            if state.status not in allowed:
                issues.append(f'{prefix}: {state.status}')
            else:
                row[prefix+'_energy_hartree'] = getattr(state, energy)
        if issues:
            row.update(status='unavailable', reason='; '.join(issues))
        else:
            delta = row['cation_energy_hartree']-row['neutral_energy_hartree']
            row.update(ionization_hartree=delta, ionization_ev=delta*hartree_ev,
                       status='provisional' if cbs else 'computed',
                       reason='CBS screening only' if cbs else 'Same finite basis and method')
            if delta <= 0:
                row.update(status='nonpositive', reason='Nonpositive ionization; review states')
        return row
    for a,m in pairs:
        finite = [pair(a,m,b,b,lookup.get((a,m,b,0)),lookup.get((a,m,b,1))) for b in observed]
        rows.extend(finite)
        usable = [r for r in finite if r['status'] == 'computed']
        # Use the largest converged common basis. Never mix different bases.
        common = dict(usable[-1], estimate='largest_basis') if usable else pair(a,m,'largest_basis',None,None,None)
        if not usable:
            common['reason'] = 'No common usable finite basis'
        rows.append(common)
        rows.append(pair(a,m,'CBS',None,cbs_lookup.get((a,m,0)),cbs_lookup.get((a,m,1)),cbs=True))
    return pd.DataFrame(rows, columns=FIELDS)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input', type=Path, required=True, help='One modern SCF energies.csv')
    p.add_argument('--fits', type=Path, help='Optional screened CBS fits.csv from this exact input')
    p.add_argument('--output', type=Path, help='New output directory (default: ionization beside input)')
    args = p.parse_args(argv)
    src = args.input.resolve()
    out = (args.output or src.parent/'ionization').resolve()
    if out.exists():
        p.error('Choose a new output directory; existing results are never overwritten')
    source_hash = digest(src)
    meta = src.parent/'metadata.json'
    source_meta = json.loads(meta.read_text(encoding='utf-8')) if meta.is_file() else None
    conversion = float((source_meta or {}).get('hartree_to_ev', HARTREE_EV))
    fits = None
    fit_meta = None
    if args.fits:
        fit_meta = json.loads((args.fits.parent/'metadata.json').read_text(encoding='utf-8'))
        if fit_meta.get('input_sha256') != source_hash:
            p.error('CBS provenance mismatch: fits must originate from this exact energies.csv')
        if fit_meta.get('source_metadata') != source_meta:
            p.error('CBS provenance mismatch: source metadata changed')
        if 'exact_bound_tol_hartree' not in fit_meta:
            p.error('Use CBS Update 4.1 or later; older screening lacks exact HF validation')
        fits = pd.read_csv(args.fits)
    results = analyze(pd.read_csv(src), fits, conversion)
    out.mkdir(parents=True, exist_ok=False)
    results.to_csv(out/'ionization.csv', index=False)
    provenance = dict(input=str(src), input_sha256=source_hash, source_metadata=source_meta,
                      fits=str(args.fits.resolve()) if args.fits else None,
                      fits_sha256=digest(args.fits) if args.fits else None, cbs_metadata=fit_meta,
                      hartree_to_ev=conversion, warning='SCF convergence and CBS screening do not establish physical accuracy')
    (out/'metadata.json').write_text(json.dumps(provenance, indent=2), encoding='utf-8')
    print(results[['atom','method','estimate','basis','status','ionization_ev','reason']].to_string(index=False))
    print(results.status.value_counts().to_string())
    print(f'Saved to {out}')


if __name__ == '__main__':
    main()
