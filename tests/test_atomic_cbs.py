import importlib.util
import unittest
from pathlib import Path
import numpy as np
import pandas as pd

PATH = Path(__file__).resolve().parents[1] / 'benchmarks/atoms/fit_basis.py'
spec = importlib.util.spec_from_file_location('atomic_cbs', PATH)
cbs = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cbs)


def data(energies, atom='He', charge=0, spin=0, solver='RHF'):
    return pd.DataFrame([dict(atom=atom, charge=charge, spin=spin, method='RHF',
                              basis=b, solver=solver, status='converged', energy_hartree=e)
                         for b, e in zip(cbs.BASES, energies)])


class AtomicCBSTests(unittest.TestCase):
    def test_exact_exponential(self):
        df = data(-2.9 + 0.1*np.exp(-np.arange(2,6)))
        row = cbs.analyze(df).iloc[0]
        self.assertEqual(row.status, 'accepted')
        self.assertAlmostEqual(row.energy_cbs_hartree, -2.9, places=9)

    def test_shuffled_basis_order(self):
        df = data(-2.9 + 0.1*np.exp(-np.arange(2,6))).iloc[::-1]
        row = cbs.analyze(df).iloc[0]
        self.assertEqual(row.largest_basis, 'cc-pV5Z')
        self.assertAlmostEqual(row.energy_cbs_hartree, -2.9, places=9)

    def test_missing_basis(self):
        row = cbs.analyze(data([-2.8,-2.85,-2.88])).iloc[0]
        self.assertEqual(row.status, 'insufficient_data')
        self.assertTrue(pd.isna(row.energy_cbs_hartree))

    def test_failed_basis(self):
        df = data([-2.8,-2.85,-2.88,-2.89])
        df.loc[3,'status'] = 'failed'
        row = cbs.analyze(df).iloc[0]
        self.assertEqual(row.status, 'insufficient_data')
        self.assertEqual(row.largest_basis, 'cc-pVQZ')

    def test_nonmonotonic(self):
        row = cbs.analyze(data([-2.8,-2.85,-2.83,-2.89])).iloc[0]
        self.assertEqual(row.status, 'rejected')
        self.assertTrue(pd.isna(row.energy_cbs_hartree))

    def test_unresolved_tail(self):
        row = cbs.analyze(data([-2.8,-2.85,-2.88,-2.88])).iloc[0]
        self.assertEqual(row.status, 'rejected')

    def test_proton(self):
        row = cbs.analyze(data([0.0], atom='H', charge=1, solver='analytic')).iloc[0]
        self.assertEqual(row.status, 'analytic')
        self.assertEqual(row.energy_cbs_hartree, 0)

    def test_duplicate(self):
        df = data([-2.8,-2.85,-2.88,-2.89])
        with self.assertRaises(ValueError):
            cbs.analyze(pd.concat([df, df]))

    def test_minao_rejected(self):
        df = data([-2.8,-2.85,-2.88,-2.89])
        df.loc[0,'basis'] = 'minao'
        with self.assertRaises(ValueError):
            cbs.analyze(df)

    def test_inconsistent_spin(self):
        df = data([-2.8,-2.85,-2.88,-2.89])
        df.loc[0,'spin'] = 2
        with self.assertRaises(ValueError):
            cbs.analyze(df)

    def test_hydrogen_real_pilot_rejected(self):
        df = data([-0.49927840341958307, -0.49980981130184265,
                   -0.4999455685829876, -0.49999453515889797],
                  atom='H', spin=1, solver='UHF')
        df['method'] = 'UHF'
        row = cbs.analyze(df).iloc[0]
        self.assertEqual(row.status, 'rejected')
        self.assertIn('below exact', row.reason)
        self.assertTrue(pd.isna(row.energy_cbs_hartree))
        self.assertAlmostEqual(row.exact_reference_hartree, -0.5)
        self.assertAlmostEqual(row.candidate_tail_hartree, -0.5000221616835345, places=10)
        self.assertGreater(row.candidate_tail_abs_error_hartree, row.largest_abs_error_hartree)

    def test_exact_hydrogen_exponential_accepted(self):
        df = data(-0.5 + 0.01*np.exp(-np.arange(2,6)), atom='H', spin=1, solver='ROHF')
        row = cbs.analyze(df).iloc[0]
        self.assertEqual(row.status, 'accepted')
        self.assertAlmostEqual(row.energy_cbs_hartree, -0.5, places=9)

    def test_helium_cation_bound(self):
        df = data(-2.00001 + 0.01*np.exp(-np.arange(2,6)),
                  atom='He', charge=1, spin=1, solver='ROHF')
        row = cbs.analyze(df).iloc[0]
        self.assertEqual(row.status, 'rejected')
        self.assertAlmostEqual(row.exact_reference_hartree, -2.0)
        self.assertTrue(pd.isna(row.energy_cbs_hartree))

    def test_approximate_dft_not_subject_to_exact_hf_bound(self):
        df = data(-0.5001 + 0.01*np.exp(-np.arange(2,6)), atom='H', spin=1, solver='UKS')
        df['method'] = 'UKS_pbe0'
        row = cbs.analyze(df).iloc[0]
        self.assertEqual(row.status, 'accepted')
        self.assertTrue(pd.isna(row.exact_reference_hartree))

    def test_finite_basis_below_bound_rejected(self):
        df = data([-0.49, -0.499, -0.4999, -0.50001], atom='H', spin=1, solver='ROHF')
        row = cbs.analyze(df).iloc[0]
        self.assertEqual(row.status, 'rejected')
        self.assertIn('Finite-basis', row.reason)
        self.assertTrue(pd.isna(row.energy_cbs_hartree))

    def test_tail_equal_to_largest_rejected(self):
        # Mock the candidates to exercise this policy in isolation. An estimate
        # slightly below 5Z and above the exact bound cannot have larger error;
        # equality is enough to fail the strict improvement criterion.
        from unittest.mock import patch
        df = data([-0.49, -0.495, -0.498, -0.499], atom='H', spin=1, solver='ROHF')
        with patch.object(cbs, 'exponential_fit', return_value=dict(energy=-0.499, decay=1., rmse=0.)):
            row = cbs.analyze(df).iloc[0]
        self.assertEqual(row.status, 'rejected')
        self.assertIn('does not improve', row.reason)

    def test_unstable_decay(self):
        row = cbs.analyze(data([-2.8,-2.82,-2.84,-2.86])).iloc[0]
        self.assertEqual(row.status, 'rejected')
        self.assertTrue(pd.isna(row.energy_cbs_hartree))


if __name__ == '__main__':
    unittest.main()
