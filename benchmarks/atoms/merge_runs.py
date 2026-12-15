"""Merge compatible completed atomic SCF runs; never run SCF or overwrite inputs."""
from __future__ import annotations
import argparse
import csv
import hashlib
import io
import json
import math
from itertools import product
from pathlib import Path
import sys
import tempfile
import shutil

import calculate as calc
import run_benchmark as pipeline

OUTPUT = Path(__file__).resolve().parent / 'outputs' / 'combined'
TIMING = (*calc.CASE_FIELDS, 'elapsed_seconds', 'status')


def table(data, fields):
    reader = csv.DictReader(io.StringIO(data.decode('utf-8-sig'), newline=''))
    if reader.fieldnames != list(fields):
        raise ValueError(f'Unexpected CSV columns: {reader.fieldnames}')
    rows = list(reader)
    if any(None in r or any(v is None for v in r.values()) for r in rows):
        raise ValueError('Malformed CSV row')
    return rows


def key(row):
    return (row['atom'], int(row['charge']), row['basis'], row['method'])


def snapshot(path):
    path = Path(path).resolve()
    if not (path/'checkpoints').is_dir():
        raise ValueError(f'Not a checkpoint-enabled source: {path}')
    with calc.run_lock(path):
        files = {name: (path/name).read_bytes() for name in ('metadata.json','energies.csv','timing.csv','attempts.csv')}
        meta = json.loads(files['metadata.json'])
        config = meta['configuration']
        fingerprint = hashlib.sha256(json.dumps(config, sort_keys=True, separators=(',', ':'), allow_nan=False).encode('utf-8')).hexdigest()
        if meta['configuration_id'] != fingerprint or meta['settings'] != config['settings']:
            raise ValueError(f'Inconsistent configuration metadata: {path}')
        settings = config['settings']
        if config['checkpoint_version'] != calc.CHECKPOINT_VERSION:
            raise ValueError('Unsupported checkpoint version')
        cases = list(product(settings['atoms'], (0,1), settings['bases'], settings['methods']))
        saved = calc.load_checkpoints(path/'checkpoints', cases, fingerprint)
        if len(saved) != len(cases):
            raise ValueError(f'Incomplete checkpoints: {path}')
        pipeline.validate_source(files['energies.csv'], meta)
        energies = table(files['energies.csv'], calc.FIELDS)
        times = table(files['timing.csv'], TIMING)
        attempts = table(files['attempts.csv'], calc.FIELDS)
        # Compare derived CSVs with finalized checkpoints, including selected energies.
        def csv_row(row, fields):
            return {f: '' if row[f] is None else str(row[f]) for f in fields}
        best = [calc.choose_result(saved[i]['rows']) for i in range(len(cases))]
        expected_times = [dict(zip(calc.CASE_FIELDS, cases[i]), elapsed_seconds=saved[i]['elapsed_seconds'], status=best[i]['status']) for i in range(len(cases))]
        expected_attempts = [r for i in range(len(cases)) for r in saved[i]['rows']]
        for actual, expected, fields in ((energies,best,calc.FIELDS),(times,expected_times,TIMING),(attempts,expected_attempts,calc.FIELDS)):
            if actual != [csv_row(r,fields) for r in expected]:
                raise ValueError(f'CSV differs from finalized checkpoints: {path}')
        for r in energies:
            a,q,b,m = key(r)
            if r['status'] != 'converged' or not math.isfinite(float(r['energy_hartree'])):
                raise ValueError(f'Nonconverged or invalid energy: {key(r)}')
            if int(r['spin']) != calc.ground_spin(a,q):
                raise ValueError(f'Unexpected spin: {key(r)}')
        return files, config, energies, times, attempts


def signature(config, final_scope=False):
    # Atom and basis subsets may differ; method subsets only in explicit final scope. Thread count, guesses,
    # grid, SCF tolerances, code hash and software/platform must match.
    excluded = ('atoms','bases','methods') if final_scope else ('atoms','bases')
    return {**config, 'settings': {k:v for k,v in config['settings'].items() if k not in excluded}}


def merge(paths, out, final_scope=False):
    out = Path(out).resolve()
    if out.exists():
        raise FileExistsError(f'Output already exists: {out}')
    sources = [Path(p).resolve() for p in paths]
    if len(sources) < 2 or len(set(sources)) != len(sources):
        raise ValueError('Provide at least two distinct source runs')
    energies, times, attempts, index, snapshots = [], [], [], [], []
    seen = set()
    reference = None
    for path in sources:
        files, config, e, t, a = snapshot(path)
        sig = signature(config, final_scope)
        if reference is None:
            reference = sig
        elif sig != reference:
            raise ValueError(f'Incompatible computational configuration: {path}')
        for row in e:
            k = key(row)
            if k in seen:
                raise ValueError(f'Duplicate case: {k}')
            seen.add(k)
            index.append(dict(zip(calc.CASE_FIELDS,k), source=str(path)))
        energies.extend(e); times.extend(t); attempts.extend(a)
        snapshots.append((path, files))
    atoms = [a for a in calc.ATOMS if any(k[0]==a for k in seen)]
    bases = [b for b in calc.BASES if any(k[2]==b for k in seen)]
    if final_scope:
        atoms = list(calc.ATOMS); bases = list(calc.BASES); methods = list(calc.METHODS)
        plan = pipeline.final_basis_plan()
        expected = {(a,q,b,m) for a in atoms for q in (0,1) for m,bs in plan.items() for b in bs}
    else:
        methods = reference['settings']['methods']
        expected = set(product(atoms,(0,1),bases,methods))
    if seen != expected:
        raise ValueError(f'Incomplete combined Cartesian inventory: {len(seen & expected)}/{len(expected)}')
    def order(row):
        a,q,b,m = key(row)
        return (calc.ATOMS[a][0],q,calc.BASES.index(b),methods.index(m))
    settings = dict(reference['settings'], atoms=atoms,bases=bases,methods=methods)
    metadata = dict(kind='merged_scf_runs', settings=settings, compatibility_signature=reference,
                    sources=[dict(path=str(p),snapshot=f'sources/{i:03d}',sha256={n:pipeline.digest(d) for n,d in f.items()}) for i,(p,f) in enumerate(snapshots)],
                    n_cases=len(seen), created_utc=pipeline.utc(), merge_code_sha256=pipeline.digest(Path(__file__).read_bytes()),
                    **reference['software'])
    if final_scope:
        metadata.update(scope=pipeline.FINAL_SCOPE, basis_by_method=plan)
    out.parent.mkdir(parents=True,exist_ok=True)
    temp = Path(tempfile.mkdtemp(prefix='.merge-', dir=out.parent))
    try:
        for i,(_,files) in enumerate(snapshots):
            folder = temp/'sources'/f'{i:03d}'
            folder.mkdir(parents=True)
            for name,data in files.items():
                (folder/name).write_bytes(data)
        calc.write_csv(temp/'energies.csv',calc.FIELDS,sorted(energies,key=order))
        calc.write_csv(temp/'timing.csv',TIMING,sorted(times,key=order))
        calc.write_csv(temp/'attempts.csv',calc.FIELDS,sorted(attempts,key=order))
        calc.write_csv(temp/'source_index.csv',(*calc.CASE_FIELDS,'source'),sorted(index,key=order))
        metadata['output_sha256'] = {n:pipeline.digest((temp/n).read_bytes()) for n in ('energies.csv','timing.csv','attempts.csv','source_index.csv')}
        calc.write_json(temp/'metadata.json',metadata)
        # mkdir reserves destination even on POSIX, where rename can replace an empty dir.
        out.mkdir(exist_ok=False)
        try:
            for item in temp.iterdir():
                item.rename(out/item.name)
        except BaseException:
            shutil.rmtree(out)
            raise
    finally:
        shutil.rmtree(temp)
    print(f'Merged {len(seen)} unique cases from {len(sources)} runs: {out}')
    return out


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--runs',nargs='+',required=True,help='Run names under outputs/scf')
    p.add_argument('--name',required=True,help='New directory under outputs/combined')
    p.add_argument('--final-scope',action='store_true',help='Require exactly H-Ar, all methods, B3LYP DZ/TZ only and all other methods DZ-5Z')
    args=p.parse_args(argv)
    try:
        pipeline.valid_name(args.name)
        paths=[calc.OUTPUT/pipeline.valid_name(n) for n in args.runs]
        merge(paths,OUTPUT/args.name,final_scope=args.final_scope)
        return 0
    except (OSError, ValueError, KeyError, TypeError, RuntimeError) as exc:
        print(f'Merge stopped: {exc}',file=sys.stderr)
        return 2

if __name__=='__main__':
    sys.exit(main())
