import importlib.util
from pathlib import Path
import unittest
import numpy as np

path = Path(__file__).resolve().parents[1]/'benchmarks/molecules/h2_fci.py'
spec = importlib.util.spec_from_file_location('h2_fci',path)
fci = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fci)

class MolecularFCITests(unittest.TestCase):
    def test_occupations(self):
        np.testing.assert_allclose(fci.natural_occupations([[1, .6],[.6, 1]]),[1.6,.4])
        np.testing.assert_allclose(fci.natural_occupations(np.eye(2)),[1,1])
    def test_invalid_density(self):
        for dm in ([[1,1],[0,1]], [[2.1,0],[0,-.1]], [[1,0],[0,.5]]):
            with self.assertRaises(ValueError): fci.natural_occupations(dm)
    def test_state_validation(self):
        fci.validate_state(-1,-1.1,0,1e-10)
        for args in ((-1,-.9,0,0),(-1,-1.1,1,0),(-1,-1.1,0,1e-3)):
            with self.assertRaises(ValueError): fci.validate_state(*args)
    def test_dense_singlet_against_full_projection(self):
        rng=np.random.default_rng(2026); n=4
        h=rng.normal(size=(n,n)); h=(h+h.T)/2
        factors=rng.normal(size=(5,n,n)); factors=(factors+factors.transpose(0,2,1))/2
        eri=np.einsum('aik,ajl->ikjl',factors,factors)
        H=np.kron(h,np.eye(n))+np.kron(np.eye(n),h)+eri.transpose(0,2,1,3).reshape(n*n,n*n)
        k,l=np.triu_indices(n); P=np.zeros((n*n,len(k)))
        for a,(i,j) in enumerate(zip(k,l)):
            P[i*n+j,a]=P[j*n+i,a]=1/np.sqrt(1+(i!=j))
        ref=np.linalg.eigvalsh(P.T@H@P)[0]
        e,ci=fci.dense_singlet(h,eri)
        self.assertAlmostEqual(e,ref,places=11)
        np.testing.assert_allclose(ci,ci.T,atol=1e-13)
        self.assertAlmostEqual(np.linalg.norm(ci),1,places=12)
        self.assertLess(np.linalg.norm(H@ci.ravel()-e*ci.ravel()),1e-10)
    def test_dense_memory_guard(self):
        with self.assertRaisesRegex(ValueError,'memory budget'):
            fci.dense_singlet(np.zeros((30,30)),None,memory=1)
    def test_fallback_after_rejected_eigenpair(self):
        h=np.diag([-1.,1.]); eri=np.zeros((2,2,2,2))
        class Solver:
            def absorb_h1e(self,*args): return None
            def contract_2e(self,_,ci,*args): return h@ci+ci@h
            def kernel(self,*args,**kwargs): return -1.5,np.diag([1.,0.])
        result=fci.solve_validated(Solver(),h,eri,2,-1.8,.1,3000,lambda *args:(0,1),lambda *args:eri)
        self.assertAlmostEqual(result[0],-1.9,places=12)
        self.assertEqual(result[4],'dense_singlet')
        self.assertTrue(result[5])
        self.assertLess(result[3],1e-10)
    def test_inventory(self):
        a = fci.parse_args(['--run-name','test','--distances','.74','6','.74'])
        self.assertEqual(a.distances,[.74,6.])
        self.assertEqual(a.bases,['cc-pVDZ'])
    def test_qz_cli(self):
        a=fci.parse_args(['--run-name','qz','--distances','.74','--bases','cc-pVQZ'])
        self.assertEqual(a.bases,['cc-pVQZ'])
    @unittest.skipUnless(importlib.util.find_spec('pyscf'), 'PySCF not installed')
    def test_physical_qz(self):
        a=fci.calculate(.74,'cc-pVQZ')
        self.assertLess(a['fci_hartree'],-1.1723321065110637)
        self.assertAlmostEqual(a['rhf_hartree'],-1.1334669663423695,places=7)
        self.assertLess(abs(a['s2']),1e-7)
        self.assertAlmostEqual(a['occupation_sum'],2,places=7)
        b=fci.calculate(.8,'cc-pVQZ')
        self.assertLessEqual(b['ci_residual_hartree'],1e-7)
        self.assertLessEqual(abs(b['s2']),1e-7)
        self.assertAlmostEqual(b['rhf_hartree'],-1.130749216195587,places=7)
    @unittest.skipUnless(importlib.util.find_spec('pyscf'), 'PySCF not installed')
    def test_physical_h2(self):
        a = fci.calculate(.74,'cc-pVDZ')
        b = fci.calculate(6,'cc-pVDZ')
        self.assertAlmostEqual(a['rhf_hartree'],-1.128700093556443,places=7)
        self.assertLess(a['fci_hartree'],a['rhf_hartree'])
        self.assertLess(abs(b['fci_hartree']+0.99855685),1e-4)
        self.assertGreater(a['occupation_1'],1.8)
        self.assertAlmostEqual(b['occupation_1'],1,places=2)
        self.assertAlmostEqual(b['occupation_2'],1,places=2)
        self.assertLess(abs(b['s2']),1e-7)
