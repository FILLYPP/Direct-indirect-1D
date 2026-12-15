"""Run or reprocess an atomic benchmark without overwriting prior analyses."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from itertools import product
from pathlib import Path
import subprocess
import sys
from datetime import datetime, timezone

import calculate

HERE = Path(__file__).resolve().parent


def digest(data):
    return hashlib.sha256(data).hexdigest()


def utc():
    return datetime.now(timezone.utc).isoformat()


def valid_name(name):
    if not name or not all(c.isascii() and (c.isalnum() or c in '_-') for c in name):
        raise ValueError('Analysis name must contain ASCII letters, numbers, underscores or hyphens')
    return name


FINAL_SCOPE = 'atomic_final_v1'


def final_basis_plan():
    return {m: list(calculate.BASES[:2] if m.endswith('_b3lyp') else calculate.BASES)
            for m in calculate.METHODS}


def expected_inventory(metadata):
    meta = metadata or {}
    settings = meta.get('settings', {})
    if meta.get('scope') == FINAL_SCOPE:
        plan = final_basis_plan()
        if (meta.get('basis_by_method') != plan or
                settings.get('atoms') != list(calculate.ATOMS) or
                settings.get('bases') != list(calculate.BASES) or
                settings.get('methods') != list(calculate.METHODS)):
            raise ValueError('Invalid final atomic scope metadata')
        return {(a,q,b,m) for a in calculate.ATOMS for q in (0,1)
                for m, bases in plan.items() for b in bases}
    if meta.get('scope') is not None or 'basis_by_method' in meta:
        raise ValueError('Unknown or inconsistent inventory scope')
    if all(k in settings for k in ('atoms','bases','methods')):
        return set(product(settings['atoms'], (0,1), settings['bases'], settings['methods']))
    return None


def validate_source(data, metadata):
    """Reject empty or demonstrably incomplete runs; legacy coverage may be unknown."""
    rows = list(csv.DictReader(data.decode('utf-8-sig').splitlines()))
    if not rows:
        raise ValueError('No SCF cases recorded')
    fields = ('atom', 'charge', 'basis', 'method')
    actual = [(r['atom'], int(r['charge']), r['basis'], r['method']) for r in rows]
    if len(set(actual)) != len(actual):
        raise ValueError('Duplicate SCF cases')
    expected = expected_inventory(metadata)
    if expected is not None:
        if set(actual) != expected:
            raise ValueError(f'Incomplete or inconsistent SCF run: {len(set(actual)&expected)}/{len(expected)} expected cases. Finish the run first.')
        coverage = 'complete_case_inventory'
    else:
        coverage = 'unknown_expected_inventory'
    if any(r['status'] not in ('converged', 'failed') for r in rows):
        raise ValueError('Unexpected SCF status')
    return dict(n_recorded=len(rows), n_failed=sum(r['status']=='failed' for r in rows), inventory=coverage)


def snapshot(src):
    """Read under the SCF lock for checkpoint-enabled runs."""
    meta_path = src.parent/'metadata.json'
    def read():
        data = src.read_bytes()
        meta_bytes = meta_path.read_bytes() if meta_path.is_file() else None
        metadata = json.loads(meta_bytes) if meta_bytes is not None else None
        if (metadata or {}).get('kind') == 'merged_scf_runs':
            if digest(data) != metadata['output_sha256']['energies.csv']:
                raise ValueError('Merged energies hash mismatch')
        return data, meta_bytes, validate_source(data, metadata)
    if (src.parent/'checkpoints').is_dir():
        with calculate.run_lock(src.parent):
            return read()
    # Legacy runs have no lock. Only analyze after their writers have stopped.
    result = read()
    if src.read_bytes() != result[0] or (meta_path.read_bytes() if meta_path.is_file() else None) != result[1]:
        raise ValueError('Source changed during snapshot; stop the writer before analysis')
    return result


def invoke(script, args):
    command = [sys.executable, str(HERE/script), *map(str, args)]
    print('>>>', script, *map(str,args), flush=True)
    subprocess.run(command, check=True)


def analyze(src, name):
    src = Path(src).resolve()
    if src.name != 'energies.csv':
        raise ValueError('Input must be a modern SCF energies.csv')
    valid_name(name)
    data, meta_bytes, coverage = snapshot(src)
    out = src.parent/'analyses'/name
    out.mkdir(parents=True, exist_ok=False)
    manifest_path = out/'pipeline.json'
    manifest = dict(status='running', started_utc=utc(), original_input=str(src),
                    input_sha256=digest(data), source_metadata_sha256=digest(meta_bytes) if meta_bytes else None,
                    coverage=coverage, stages=[],
                    scripts={s:digest((HERE/s).read_bytes()) for s in
                             ('run_benchmark.py','fit_basis.py','ionization.py','plot_ionization.py')})
    def save():
        calculate.write_json(manifest_path, manifest)
    save()
    try:
        source = out/'source'
        source.mkdir()
        copied = source/'energies.csv'
        copied.write_bytes(data)
        if meta_bytes is not None:
            (source/'metadata.json').write_bytes(meta_bytes)
        stages = [
            ('fit_basis.py', ['--input', copied, '--output', out/'cbs'], out/'cbs'/'fits.csv'),
            ('ionization.py', ['--input', copied, '--fits', out/'cbs'/'fits.csv', '--output', out/'ionization'], out/'ionization'/'ionization.csv'),
            ('plot_ionization.py', ['--input', out/'ionization'/'ionization.csv', '--output', out/'benchmark'], out/'benchmark'/'metrics.csv'),
        ]
        for script, args, artifact in stages:
            stage = dict(script=script, status='running', started_utc=utc())
            manifest['stages'].append(stage)
            save()
            invoke(script, args)
            if not artifact.is_file():
                raise RuntimeError(f'Missing stage output: {artifact}')
            stage.update(status='completed', finished_utc=utc(), artifact=str(artifact.relative_to(out)), sha256=digest(artifact.read_bytes()))
            save()
        manifest['status'] = 'completed'
        print(f'Analysis completed: {out}', flush=True)
        return out
    except BaseException as exc:
        manifest.update(status='interrupted' if isinstance(exc, KeyboardInterrupt) else 'failed', error=str(exc))
        if manifest['stages'] and manifest['stages'][-1]['status'] == 'running':
            manifest['stages'][-1]['status'] = manifest['status']
        raise
    finally:
        manifest['finished_utc'] = utc()
        save()


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, epilog='run forwards remaining options to calculate.py. See calculate.py --help for SCF options.')
    p.add_argument('mode', choices=['run','analyze'])
    p.add_argument('--input', type=Path, help='Existing energies.csv (analyze only)')
    p.add_argument('--analysis-name', required=True)
    args, scf_args = p.parse_known_args(argv)
    try:
        valid_name(args.analysis_name)
        if args.mode == 'analyze':
            if args.input is None or scf_args:
                p.error('analyze requires --input and accepts no SCF options')
            src = args.input.resolve()
        else:
            if args.input is not None:
                p.error('--input is only for analyze')
            settings = calculate.parse_args(scf_args)
            if not settings.run_name:
                p.error('run requires explicit --run-name')
            src = calculate.OUTPUT/settings.run_name/'energies.csv'
            if (src.parent/'analyses'/args.analysis_name).exists():
                raise ValueError('Analysis name already exists; choose a new name')
            # Nonzero (including failed cases or interruption) stops before analysis.
            invoke('calculate.py', scf_args)
        analyze(src, args.analysis_name)
        return 0
    except KeyboardInterrupt:
        print('Interrupted; SCF checkpoints and existing analyses preserved.', file=sys.stderr)
        return 130
    except subprocess.CalledProcessError as exc:
        print(f'Stage stopped (exit {exc.returncode}); no downstream stage executed.', file=sys.stderr)
        return exc.returncode if exc.returncode > 0 else 1
    except (OSError, ValueError, RuntimeError, KeyError) as exc:
        print(f'Pipeline stopped: {exc}', file=sys.stderr)
        return 2


if __name__ == '__main__':
    sys.exit(main())
