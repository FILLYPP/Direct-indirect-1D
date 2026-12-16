import unittest
from benchmarks.molecules.audit_reference import REFERENCE, inspect_table, compare_tables
import pandas as pd


class MolecularReferenceTests(unittest.TestCase):
    def test_raw_audit(self):
        d=pd.read_csv(REFERENCE/'raw_data.csv')
        stats, _, _=inspect_table(d)
        self.assertEqual(stats['rows'],8600)
        self.assertEqual(stats['reversed_comparisons'],4275)
        self.assertEqual(stats['above_1mev'],94)
        self.assertEqual(stats['above_0p1ev'],86)
        self.assertEqual(stats['boundary_minima'],94)
        self.assertAlmostEqual(stats['max_reversed_delta_ev'],384.41156,places=4)

    def test_sorted_is_equivalent(self):
        stats,_=compare_tables(pd.read_csv(REFERENCE/'raw_data.csv'),pd.read_csv(REFERENCE/'sorted_raw_data.csv'))
        self.assertEqual(stats['shared'],8600)
        self.assertEqual(stats['left_only']+stats['right_only'],0)
        self.assertLess(stats['max_delta_ev'],1e-10)

    def test_selected_dft_disagrees(self):
        stats,_=compare_tables(pd.read_csv(REFERENCE/'FM_DFT_data.csv'),pd.read_csv(REFERENCE/'raw_data.csv'))
        self.assertEqual(stats['shared'],760)
        self.assertEqual(stats['above_1mev'],39)
        self.assertEqual(stats['above_0p1ev'],35)

    def test_selected_hf(self):
        stats,_,_=inspect_table(pd.read_csv(REFERENCE/'FM_HF_data.csv'))
        self.assertEqual(stats['rows'],1425)
        self.assertEqual(stats['unordered_pairs'],14)
        self.assertEqual(stats['above_1mev'],0)
