import contextlib
import importlib.util
import io
import unittest
from pathlib import Path
from types import SimpleNamespace
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('molecular_scf_bs',ROOT/'benchmarks/molecules/calculate_scf.py')
m=importlib.util.module_from_spec(spec); spec.loader.exec_module(m)

class FakeMol:
    natm=2
    nelec=(1,1)
    def atom_charge(self,i): return 1
    def intor_symmetric(self,name):
        assert name=='int1e_ovlp'
        return np.array([[2.,.1,.2,.1],[.1,1.,.1,.2],[.2,.1,3.,.1],[.1,.2,.1,1.]])
    def aoslice_by_atom(self): return np.array([[0,2,0,2],[2,4,2,4]])

class BrokenSymmetryTests(unittest.TestCase):
    def args(self,*extra): return m.parse_args(['--run-name','bs','--molecules','H2','--methods','UHF','UKS_pbe0','--guesses','atom','minao','localized_h2',*extra])
    def test_inventory(self):
        self.assertEqual(len(m.cases(self.args())),2)
        for extra in [('--molecules','CO'),('--methods','RHF'),('--spin','2')]:
            with contextlib.redirect_stderr(io.StringIO()),self.assertRaises(SystemExit): self.args(*extra)
    def test_normalized_localized_seed(self):
        mol=FakeMol();dm=m.localized_h2_density(mol);s=mol.intor_symmetric('int1e_ovlp')
        self.assertEqual(dm.shape,(2,4,4));self.assertAlmostEqual(dm[0,0,0],.5);self.assertAlmostEqual(dm[1,2,2],1/3)
        np.testing.assert_allclose(np.einsum('sij,ji->s',dm,s),[1.,1.]);self.assertEqual(np.count_nonzero(dm),2)
    def test_reject_wrong_electron_count(self):
        mol=FakeMol();mol.nelec=(2,0)
        with self.assertRaises(ValueError): m.localized_h2_density(mol)
    def test_evaluate_selects_lower_localized(self):
        class MF:
            def __init__(self,mol):
                self.mol=mol;self.grids=SimpleNamespace();self.mo_coeff=[1];self.mo_energy=[[-.5,.3],[-.5,.3]];self.mo_occ=[[1.,0.],[1.,0.]];self.converged=True
            def kernel(self,dm0=None):
                self.e_tot=-1. if dm0 is not None else -.75
                self.s2=1. if dm0 is not None else 0.
            def spin_square(self): return self.s2,1.
            def dip_moment(self,**kw): return 0.,0.,0.
        a=self.args(); backend=SimpleNamespace(UHF=MF,UKS=MF)
        for c in m.cases(a):
            rows=m.evaluate(c,a,SimpleNamespace(M=lambda **kw:FakeMol()),backend,backend,27.2)
            self.assertEqual([r['guess'] for r in rows],['atom','minao','localized_h2']);self.assertEqual(m.best(rows)['guess'],'localized_h2');self.assertEqual(m.best(rows)['s2'],1.)
    @unittest.skipUnless(importlib.util.find_spec('pyscf'),'PySCF not installed')
    def test_real_uhf_stretched(self):
        from pyscf import gto,scf,dft,lib
        lib.num_threads(2)
        a=self.args('--methods','UHF','--distances','6.0'); rows=m.evaluate(m.cases(a)[0],a,gto,scf,dft,27.211386245981)
        r=next(r for r in rows if r['guess']=='localized_h2' and r['status']=='converged')
        self.assertLess(r['energy_hartree'],-.99);self.assertGreater(r['s2'],.9);self.assertLess(r['s2'],1.1)

if __name__=='__main__': unittest.main()
