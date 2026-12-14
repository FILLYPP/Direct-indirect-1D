import csv
import importlib.util
import json
import tempfile
import unittest
from pathlib import Path

spec = importlib.util.spec_from_file_location('atomic_checkpoint_calculate', Path(__file__).resolve().parents[1] / 'benchmarks/atoms/calculate.py')
calc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(calc)


class CheckpointTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.out = Path(self.temp.name)
        self.cases = [('H', q, 'cc-pVDZ', 'UHF') for q in (0, 1)]
        self.args = calc.parse_args(['--atoms', 'H', '--methods', 'UHF', '--run-name', 'test'])
        self.payload, self.fingerprint = calc.configuration(self.args, {'pyscf': 'mock'})
        self.checkpoints = calc.init_checkpoint(self.out, self.payload, self.fingerprint, False)

    def evaluate(self, *case):
        atom, charge, basis, method = case
        return calc.evaluate_case(atom, 1, basis, method, None, None, None, None, 27.2) if charge else [dict(
            atom=atom, charge=charge, spin=1, basis=basis, method=method, solver='UHF', guess='1e', stage='scf',
            status='converged', energy_hartree=-0.499, energy_ev=-0.499*27.2, s2=.75, target_s2=.75,
            spin_excess=0., message='synthetic test')]

    def test_interrupt_resume_and_rebuild_csv(self):
        def interrupted(*case):
            if case[1] == 1:
                raise KeyboardInterrupt
            return self.evaluate(*case)
        with self.assertRaises(KeyboardInterrupt):
            calc.run_cases(self.out, self.checkpoints, self.cases, self.fingerprint, interrupted)
        self.assertEqual(len(list(self.checkpoints.glob('case_*.json'))), 1)
        (self.out/'energies.csv').write_text('partial file', encoding='utf-8')
        calls = []
        def resume(*case):
            calls.append(case)
            return self.evaluate(*case)
        self.assertEqual(calc.run_cases(self.out, self.checkpoints, self.cases, self.fingerprint, resume), 0)
        self.assertEqual(calls, [self.cases[1]])
        for filename in ('energies.csv', 'attempts.csv', 'timing.csv'):
            with (self.out/filename).open(newline='', encoding='utf-8') as f:
                rows = list(csv.DictReader(f))
                self.assertEqual([int(r['charge']) for r in rows], [0, 1])
        self.assertEqual(calc.run_cases(self.out, self.checkpoints, self.cases, self.fingerprint,
                                       lambda *c: self.fail('completed case recomputed')), 0)

    def test_configuration_guard(self):
        same = calc.parse_args(['--atoms', 'H', '--methods', 'UHF', '--run-name', 'test', '--resume'])
        payload, fp = calc.configuration(same, {'pyscf': 'mock'})
        self.assertEqual(fp, self.fingerprint)
        self.assertEqual(calc.init_checkpoint(self.out, payload, fp, True), self.checkpoints)
        same.grid_level = 7
        payload, fp = calc.configuration(same, {'pyscf': 'mock'})
        with self.assertRaisesRegex(ValueError, 'Resume refused'):
            calc.init_checkpoint(self.out, payload, fp, True)

    def test_legacy_run_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            p = Path(directory)
            (p/'metadata.json').write_text('{}', encoding='utf-8')
            with self.assertRaisesRegex(ValueError, 'No checkpoint-enabled run'):
                calc.init_checkpoint(p, self.payload, self.fingerprint, True)

    def test_atomic_write_preserves_old_file(self):
        p = self.out/'file.json'
        calc.write_json(p, {'old': True})
        def fail(f):
            f.write('partial')
            raise RuntimeError('simulated write failure')
        with self.assertRaises(RuntimeError):
            calc.atomic_write(p, fail)
        self.assertEqual(json.loads(p.read_text()), {'old': True})

    def test_failed_case_is_retained(self):
        def failed(*case):
            rows = self.evaluate(*case)
            rows[0]['status'] = 'not_converged'
            return rows
        self.assertEqual(calc.run_cases(self.out, self.checkpoints, self.cases, self.fingerprint, failed), 1)
        self.assertEqual(calc.run_cases(self.out, self.checkpoints, self.cases, self.fingerprint,
                                       lambda *c: self.fail('finalized case recomputed')), 1)

    def test_lock(self):
        with calc.run_lock(self.out):
            with self.assertRaisesRegex(RuntimeError, 'locked'):
                with calc.run_lock(self.out):
                    pass
        with calc.run_lock(self.out):
            pass
