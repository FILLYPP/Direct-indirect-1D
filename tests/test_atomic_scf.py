import importlib.util
import unittest
from pathlib import Path

spec = importlib.util.spec_from_file_location('atomic_calculate', Path(__file__).resolve().parents[1] / 'benchmarks/atoms/calculate.py')
calc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(calc)


class AtomicSCFTests(unittest.TestCase):
    def test_ground_spin(self):
        for atom, (z, _, _) in calc.ATOMS.items():
            for q in (0, 1):
                s = calc.ground_spin(atom, q)
                self.assertEqual((z-q-s) % 2, 0)
                self.assertGreaterEqual(z-q, s)
        self.assertEqual(calc.ground_spin('O', 1), 3)
        self.assertEqual(calc.ground_spin('N', 0), 3)
        self.assertEqual(calc.ground_spin('C', 1), 1)
        self.assertEqual(calc.ground_spin('H', 1), 0)

    def test_solver_labels(self):
        self.assertEqual(calc.solver_name('RHF', 1), 'ROHF')
        self.assertEqual(calc.solver_name('RKS_pbe0', 2), 'ROKS')
        self.assertEqual(calc.solver_name('RKS_pbe0', 0), 'RKS')
        self.assertEqual(calc.solver_name('UKS_pbe0', 0), 'UKS')

    def test_select_converged(self):
        rows = [dict(status='not_converged', energy_hartree=-10),
                dict(status='converged', energy_hartree=-2),
                dict(status='converged', energy_hartree=-3),
                dict(status='converged', energy_hartree=float('nan'))]
        self.assertEqual(calc.choose_result(rows)['energy_hartree'], -3)
        self.assertEqual(calc.choose_result(rows[:1])['status'], 'failed')
        self.assertIsNone(calc.choose_result(rows[:1])['energy_hartree'])

    def test_bare_proton(self):
        rows = calc.evaluate_case('H', 1, 'cc-pVDZ', 'UHF', None, None, None, None, 27.2)
        self.assertEqual(rows[0]['energy_hartree'], 0)
        self.assertEqual(rows[0]['s2'], 0)
        self.assertEqual(rows[0]['solver'], 'analytic')

    @unittest.skipUnless(importlib.util.find_spec('pyscf'), 'PySCF not installed')
    def test_hydrogen_pyscf(self):
        from pyscf import gto, scf, dft, lib
        lib.num_threads(1)
        args = calc.parse_args(['--guesses', '1e'])
        rows = calc.evaluate_case('H', 0, 'cc-pV5Z', 'UHF', args, gto, scf, dft, 27.211386)
        best = calc.choose_result(rows)
        self.assertEqual(best['status'], 'converged')
        self.assertAlmostEqual(best['energy_hartree'], -0.5, places=4)
        self.assertAlmostEqual(best['s2'], 0.75, places=6)
