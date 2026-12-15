"""Merge tests using synthetic checkpoint-enabled runs, without PySCF."""
import json
from pathlib import Path
import tempfile
import unittest
from itertools import product
import calculate as calc
import merge_runs as merge
import run_benchmark as pipe

class MergeTests(unittest.TestCase):
    def setUp(self):
        temp=tempfile.TemporaryDirectory(); self.addCleanup(temp.cleanup)
        self.root=Path(temp.name)
        self.out=self.root/'combined'
    def run_fixture(self,name,basis,atoms=('H',),threads=2,grid=5,complete=True,methods=('UHF',)):
        path=self.root/name; path.mkdir()
        args=calc.parse_args(['--atoms',*atoms,'--bases',basis,'--methods',*methods,'--threads',str(threads),'--grid-level',str(grid)])
        config,fp=calc.configuration(args,{'python':'test','pyscf':'test'})
        folder=calc.init_checkpoint(path,config,fp,False)
        cases=list(product(args.atoms,(0,1),args.bases,args.methods))
        saved={}
        for i,(a,q,b,m) in enumerate(cases if complete else cases[:-1]):
            spin=calc.ground_spin(a,q); target=spin/2*(spin/2+1)
            e=0.0 if (a,q)==('H',1) else -0.499*calc.ATOMS[a][0]**2+0.3*q
            row=dict(atom=a,charge=q,basis=b,method=m,spin=spin,solver='analytic' if (a,q)==('H',1) else calc.solver_name(m,spin),guess='none' if e==0 else 'minao',stage='analytic' if e==0 else 'scf',status='converged',energy_hartree=e,energy_ev=e*27.211386,s2=target,target_s2=target,spin_excess=0.0,message='')
            saved[i]=dict(index=i,case=[a,q,b,m],configuration_id=fp,elapsed_seconds=0.1,rows=[row])
            calc.write_json(folder/f'case_{i:06d}.json',saved[i])
        calc.export_results(path,saved)
        return path
    def pair(self):
        return self.run_fixture('dz','cc-pVDZ'), self.run_fixture('tz','cc-pVTZ')
    def test_merge_and_provenance(self):
        a,b=self.pair(); before=(a/'energies.csv').read_bytes()
        merge.merge([a,b],self.out)
        meta=json.loads((self.out/'metadata.json').read_text())
        self.assertEqual(meta['n_cases'],4)
        self.assertEqual(pipe.snapshot(self.out/'energies.csv')[2]['n_recorded'],4)
        self.assertEqual(before,(a/'energies.csv').read_bytes())
        self.assertEqual(before,(self.out/'sources/000/energies.csv').read_bytes())
    def test_duplicate(self):
        a=self.run_fixture('a','cc-pVDZ'); b=self.run_fixture('b','cc-pVDZ')
        with self.assertRaisesRegex(ValueError,'Duplicate'): merge.merge([a,b],self.out)
    def test_grid_mismatch(self):
        a=self.run_fixture('a','cc-pVDZ'); b=self.run_fixture('b','cc-pVTZ',grid=7)
        with self.assertRaisesRegex(ValueError,'Incompatible'): merge.merge([a,b],self.out)
    def test_threads_mismatch(self):
        a=self.run_fixture('a','cc-pVDZ'); b=self.run_fixture('b','cc-pVTZ',threads=4)
        with self.assertRaisesRegex(ValueError,'Incompatible'): merge.merge([a,b],self.out)
    def test_incomplete_source(self):
        a=self.run_fixture('a','cc-pVDZ'); b=self.run_fixture('b','cc-pVTZ',complete=False)
        with self.assertRaisesRegex(ValueError,'Incomplete'): merge.merge([a,b],self.out)
    def test_incomplete_combined(self):
        a=self.run_fixture('a','cc-pVDZ',atoms=('H','He')); b=self.run_fixture('b','cc-pVTZ')
        with self.assertRaisesRegex(ValueError,'Incomplete combined'): merge.merge([a,b],self.out)
    def test_tampered_csv(self):
        a,b=self.pair(); p=a/'energies.csv'; p.write_text(p.read_text().replace('-0.499','-0.498'))
        with self.assertRaisesRegex(ValueError,'CSV differs'): merge.merge([a,b],self.out)
    def test_no_overwrite(self):
        a,b=self.pair(); self.out.mkdir()
        with self.assertRaises(FileExistsError): merge.merge([a,b],self.out)
