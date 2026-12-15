"""Final-scope integration: synthetic checkpoints, not electronic-structure runs."""
import json
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"benchmarks"/"atoms"))
import unittest
import pandas as pd
import calculate as calc
import merge_runs as merge
import run_benchmark as pipe
import analyze_convergence as ac
import fit_basis
import ionization
import test_atomic_merge as tm

class FinalScopeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.fixture=tm.MergeTests(); cls.fixture.setUp()
        cls.addClassCleanup(cls.fixture.doCleanups)
        plan=pipe.final_basis_plan()
        cls.runs=[cls.fixture.run_fixture('final'+str(i),b,atoms=tuple(calc.ATOMS),methods=tuple(m for m in calc.METHODS if b in plan[m])) for i,b in enumerate(calc.BASES)]
        cls.out=merge.merge(cls.runs,cls.fixture.out,final_scope=True)
        cls.meta=json.loads((cls.out/'metadata.json').read_text())
    def test_final_inventory(self):
        self.assertEqual(self.meta['n_cases'],1008)
        self.assertEqual(len(pipe.expected_inventory(self.meta)),1008)
        self.assertEqual(pipe.snapshot(self.out/'energies.csv')[2]['n_recorded'],1008)
    def test_missing_basis_rejected(self):
        with self.assertRaisesRegex(ValueError,'Incomplete combined'):
            merge.merge(self.runs[:-1],self.fixture.root/'missing',final_scope=True)
    def test_unplanned_basis_rejected(self):
        x=self.fixture.run_fixture('unexpected','cc-pVQZ',atoms=tuple(calc.ATOMS),methods=('UKS_b3lyp',))
        with self.assertRaisesRegex(ValueError,'Incomplete combined'):
            merge.merge(self.runs+[x],self.fixture.root/'extra',final_scope=True)
    def test_legacy_merge_remains_strict(self):
        with self.assertRaisesRegex(ValueError,'Incompatible'):
            merge.merge(self.runs,self.fixture.root/'strict')
    def test_declared_scope_not_inferred(self):
        meta=dict(self.meta,basis_by_method={})
        with self.assertRaisesRegex(ValueError,'Invalid final atomic scope'):
            pipe.expected_inventory(meta)
    def test_postprocessing(self):
        e=pd.read_csv(self.out/'energies.csv');t=pd.read_csv(self.out/'timing.csv')
        f=fit_basis.analyze(e);i=ionization.analyze(e,f);r=pd.read_csv(ac.NIST)
        out=ac.tables(e,t,f,i,r,metadata=self.meta)
        self.assertEqual(len(out['finite_errors']),504)
        self.assertEqual(len(out['energy_steps']),720)
        self.assertEqual(len(out['spin_diagnostics']),1008)
        self.assertEqual(len(out['planned_basis_coverage'].query("scope_status == 'not_planned'")),4)
        self.assertEqual(len(f),288)
        self.assertTrue(f.query("method.str.endswith('_b3lyp') and status != 'analytic'",engine='python').status.eq('insufficient_data').all())
        with self.assertRaises(ValueError): ac.tables(e,t,f,i,r)
    def test_pipeline_final_scope(self):
        analysis=pipe.analyze(self.out/'energies.csv','integration')
        frames, hashes, conversion=ac.load_inputs(self.out,analysis)
        tables=ac.tables(*frames,hartree_ev=conversion,metadata=self.meta)
        self.assertEqual(len(tables['finite_errors']),504)
        self.assertEqual(len(tables['planned_basis_coverage']),32)
