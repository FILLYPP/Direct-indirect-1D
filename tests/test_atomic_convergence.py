"""Consolidated diagnostics tests; no electronic-structure execution."""
import sys
import json
from pathlib import Path
import unittest
import tempfile
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'benchmarks'/'atoms'))
import analyze_convergence as ac
import ionization
import fit_basis

class ConvergenceTests(unittest.TestCase):
    def fixture(self):
        rows=[]
        for a,z in [('H',1),('He',2)]:
            for q in (0,1):
                spin=ionization.ground_spin(a,q)
                for i,b in enumerate(ac.BASES):
                    e=0.0 if (a,q)==('H',1) else (-.5 if a=='H' else -2 if q else -2.86)+.01*np.exp(-i-1)
                    rows.append(dict(atom=a,charge=q,spin=spin,basis=b,method='UHF',solver='analytic' if e==0 else 'UHF',status='converged',energy_hartree=e,s2=spin/2*(spin/2+1)))
        e=pd.DataFrame(rows);t=e[ac.KEY+['status']].assign(elapsed_seconds=1.0)
        f=fit_basis.analyze(e);i=ionization.analyze(e,f);r=pd.read_csv(ac.NIST)
        return e,t,f,i,r
    def test_inventory_and_steps(self):
        t=ac.tables(*self.fixture());self.assertEqual(len(t['finite_errors']),8);self.assertEqual(len(t['energy_steps']),12);self.assertEqual(len(t['spin_diagnostics']),16);self.assertTrue((t['spin_diagnostics'].spin_excess==0).all());self.assertEqual(t['cost_precision'].seconds.sum(),16)
    def test_incomplete_rejected(self):
        e,t,f,i,r=self.fixture()
        with self.assertRaises(ValueError): ac.tables(e.iloc[:-1],t,f,i,r)
    def test_duplicate_rejected(self):
        e,t,f,i,r=self.fixture()
        with self.assertRaises(ValueError): ac.tables(pd.concat([e,e.iloc[:1]]),t,f,i,r)
    def test_delta_mismatch_rejected(self):
        e,t,f,i,r=self.fixture();i.loc[i.estimate=='cc-pVDZ','ionization_ev']+=1
        with self.assertRaises(ValueError): ac.tables(e,t,f,i,r)
    def test_paired_excludes_unavailable(self):
        e,t,f,i,r=self.fixture();i.loc[i.estimate=='CBS','status']='unavailable';i.loc[i.estimate=='CBS','ionization_ev']=np.nan
        f.loc[f.status=='accepted','status']='rejected'; f.loc[f.status=='rejected','energy_cbs_hartree']=np.nan
        i=ionization.analyze(e,f)
        self.assertTrue(ac.tables(e,t,f,i,r)['cbs_paired'].empty)
    def test_figure_exports(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d);ac.figures(ac.tables(*self.fixture()),p)
            self.assertEqual(len(list(p.glob('*.png'))),8);self.assertEqual(len(list(p.glob('*.pdf'))),8)

    def test_completed_merge_integration(self):
        import test_atomic_merge as tm
        import merge_runs, run_benchmark
        fixture=tm.MergeTests(); fixture.setUp()
        self.addCleanup(fixture.doCleanups)
        runs=[fixture.run_fixture('b'+str(i),b) for i,b in enumerate(ac.BASES)]
        merged=merge_runs.merge(runs,fixture.out)
        analysis=run_benchmark.analyze(merged/'energies.csv','v1')
        frames,hashes,conversion=ac.load_inputs(merged,analysis)
        self.assertEqual(len(ac.tables(*frames,hartree_ev=conversion)['finite_errors']),4)
        # Replay a Windows manifest on any host; hashes still must match.
        manifest_path=analysis/'pipeline.json'
        manifest=json.loads(manifest_path.read_text(encoding='utf-8'))
        for stage in manifest['stages']:
            stage['artifact']=stage['artifact'].replace('/', '\\')
        manifest_path.write_text(json.dumps(manifest),encoding='utf-8')
        frames,hashes,conversion=ac.load_inputs(merged,analysis)
        self.assertEqual(len(ac.tables(*frames,hartree_ev=conversion)['finite_errors']),4)
        original=manifest['stages'][0]['artifact']
        manifest['stages'][0]['artifact']='..\\fits.csv'
        manifest_path.write_text(json.dumps(manifest),encoding='utf-8')
        with self.assertRaisesRegex(ValueError,'Unexpected analysis stage'):
            ac.load_inputs(merged,analysis)
        manifest['stages'][0]['artifact']=original
        manifest_path.write_text(json.dumps(manifest),encoding='utf-8')
        with (analysis/'cbs/fits.csv').open('a') as f: f.write('tampered')
        with self.assertRaisesRegex(ValueError,'Stage artifact hash mismatch'):
            ac.load_inputs(merged,analysis)
        # Restore the fit table before exercising merged-file integrity.
        p=analysis/'cbs/fits.csv'; p.write_bytes(p.read_bytes()[:-len(b'tampered')])
        with (merged/'timing.csv').open('a') as f: f.write('tampered')
        with self.assertRaises(ValueError): ac.load_inputs(merged,analysis)
