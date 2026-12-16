import importlib.util
from pathlib import Path
import unittest
import tempfile
import csv
import json
from unittest.mock import patch
import numpy as np
p=Path(__file__).resolve().parents[1]/'benchmarks/molecules/analyze_equilibrium.py'
spec=importlib.util.spec_from_file_location('eq',p); eq=importlib.util.module_from_spec(spec);spec.loader.exec_module(eq)
class EquilibriumTests(unittest.TestCase):
    def test_parabola(self):
        r=np.linspace(.68,.8,7); e=-1+0.5*1.4*(r-.747)**2
        v=eq.analyze('H2','RHF','cc-pVDZ',list(zip(r,e)))
        self.assertEqual(v['status'],'estimated'); self.assertAlmostEqual(v['re_angstrom'],.747,10); self.assertAlmostEqual(v['curvature_ha_a2'],1.4,9)
    def test_boundary(self):
        r=np.linspace(1.15,1.27,7);e=(r-1.10)**2
        self.assertEqual(eq.analyze('O2','RHF','cc-pVDZ',list(zip(r,e)))['status'],'unavailable')
    def test_duplicate(self):
        with self.assertRaises(ValueError):eq.fit_local([1,1,2],[0,0,1],2,3)
    def test_frequency_mass(self):
        self.assertGreater(eq.frequency('H2',1.),eq.frequency('O2',1.))
    def test_insufficient(self):
        self.assertEqual(eq.analyze('H2','FCI','cc-pVDZ',[(.7,-1),(.8,-1.1),(.9,-1)])['status'],'unavailable')
    def test_fci_compatible_versions(self):
        # Build minimal complete campaigns using both actual source hashes.
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            new=eq.digest(p.parent/'h2_fci.py')
            old='f858e1d58a8000173c9bbd3c8093ddcfc80d7b1321fa461d5cfb5b93c710cc05'
            self.assertNotEqual(old,new)
            self.assertIn(new,eq.FCI_COMPATIBLE_HASHES)
            for run,basis,h in [('dz','cc-pVDZ',old),('qz','cc-pVQZ',new)]:
                folder=root/'fci'/run; folder.mkdir(parents=True)
                path=folder/'fci.csv'
                with path.open('w',newline='') as stream:
                    w=csv.writer(stream); w.writerow(['distance_angstrom','basis','status','fci_hartree']); w.writerow([.74,basis,'converged',-1.16])
                meta=dict(status='completed',csv_sha256=eq.digest(path),settings=dict(distances=[.74],bases=[basis]),code_sha256=h,pyscf='same',numpy='same',scipy='same',rhf_conv_tol=1e-10,rhf_conv_tol_grad=1e-6,fci_conv_tol=1e-12)
                (folder/'metadata.json').write_text(json.dumps(meta))
            with patch.object(eq,'ROOT',root):
                groups,prov=eq.read_runs([],['dz','qz'])
                self.assertEqual(len(groups),2)
                self.assertEqual([x['code_sha256'] for x in prov],[old,new])
                mp=root/'fci/qz/metadata.json'; meta=json.loads(mp.read_text());meta['code_sha256']='unknown';mp.write_text(json.dumps(meta))
                with self.assertRaisesRegex(ValueError,'Incompatible protocols'):eq.read_runs([],['dz','qz'])
                meta['code_sha256']=new;meta['fci_conv_tol']=1e-8;mp.write_text(json.dumps(meta))
                with self.assertRaisesRegex(ValueError,'Incompatible protocols'):eq.read_runs([],['dz','qz'])
                with self.assertRaisesRegex(ValueError,'Missing campaign files'):eq.read_runs([],['missing'])
if __name__=='__main__': unittest.main()
