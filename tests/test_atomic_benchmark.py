"""Tests for reference comparison, without PySCF."""
import importlib.util
from pathlib import Path
import unittest

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("atomic_plot", ROOT / "benchmarks/atoms/plot_ionization.py")
module = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(module)


class AtomicBenchmarkTests(unittest.TestCase):
    def test_reference_and_archive(self):
        reference = pd.read_csv(module.NIST)
        self.assertEqual(len(reference), 18)
        self.assertAlmostEqual(reference.loc[reference.atom == "C", "ionization_ev"].iloc[0], 11.260288)
        errors = module.compare(pd.read_csv(module.REFERENCE), reference)
        self.assertEqual(len(errors), 288)
        summary = module.summarize(errors)
        self.assertEqual(len(summary), 16)
        self.assertTrue((summary.n_atoms == 18).all())

    def test_error_metrics(self):
        reference = pd.DataFrame({"atom": ["H", "He"], "atomic_number": [1, 2], "ionization_ev": [10., 20.]})
        calculated = pd.DataFrame({"atom": ["H", "He"], "method": ["test", "test"],
                                   "ionizE_cbs": [9., 21.], "ionizE_largeb": [10., 20.]})
        summary = module.summarize(module.compare(calculated, reference)).set_index("estimate")
        self.assertAlmostEqual(summary.loc["CBS", "bias_ev"], 0.)
        self.assertAlmostEqual(summary.loc["CBS", "mae_ev"], 1.)
        self.assertAlmostEqual(summary.loc["CBS", "rmse_ev"], 1.)
        self.assertAlmostEqual(summary.loc["largest_basis", "rmse_ev"], 0.)

    def test_missing_reference_rejected(self):
        reference = pd.read_csv(module.NIST).query("atom != 'C'")
        with self.assertRaises(ValueError):
            module.compare(pd.read_csv(module.REFERENCE), reference)
