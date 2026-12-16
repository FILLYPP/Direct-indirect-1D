import contextlib
import csv
import importlib.util
import io
import json
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

ROOT=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('molecular_scf',ROOT/'benchmarks/molecules/calculate_scf.py')
m=importlib.util.module_from_spec(spec); spec.loader.exec_module(m)

class MolecularSCFTests(unittest.TestCase):
    def args(self,*extra):
        return m.parse_args(['--run-name','test',*extra])

    def test_default_inventory(self):
        cases=m.cases(self.args()); self.assertEqual(len(cases),12)
        self.assertEqual({(c[0],c[4]) for c in cases},{('H2',0),('CO',0),('O2',2)})
        self.assertEqual(m._shared.solver_name('RKS_pbe0',2),'ROKS')

    def test_reverse_and_spin(self):
        c=m.cases(self.args('--molecules','CO','--reverse','--distances','1.1','1.2','1.1'))
        self.assertEqual(len(c),8); self.assertEqual(c[0][1:3],('O','C'))
        self.assertEqual(m.cases(self.args('--molecules','NO'))[0][4],1)
        with contextlib.redirect_stderr(io.StringIO()),self.assertRaises(SystemExit): self.args('--molecules','NO','--spin','0')

    def test_frontier(self):
        q=m.frontier([-1.,-.4,.2],[2,2,0],'RHF',1.)
        self.assertAlmostEqual(q['orbital_gap_ev'],.6)
        u=m.frontier([[-1,-.2,.3],[-.8,.1,.4]],[[1,1,0],[1,0,0]],'UHF',1.)
        self.assertAlmostEqual(u['orbital_gap_ev'],.3)
        self.assertAlmostEqual(u['gap_alpha_ev'],.5)
        self.assertAlmostEqual(u['gap_beta_ev'],.9)
        self.assertIsNone(m.frontier([-1,.5],[1,0],'ROHF',1.)['orbital_gap_ev'])
        with self.assertRaises(ValueError): m.frontier([-1,.5],[1.5,.5],'RHF',1.)

    def fake(self,c,e=-1.):
        return [dict(zip(m.KEYS,c),solver='RHF',guess='atom',stage='scf',status='converged',target_s2=0.,message='',**{**dict.fromkeys(m.PROPS), 'energy_hartree':e,'energy_ev':e*27.2})]

    def test_lowest_and_failure(self):
        c=m.cases(self.args())[0]; a=self.fake(c,-1)[0]; b=self.fake(c,-2)[0]; bad=dict(a,status='not_converged',energy_hartree=-3.)
        self.assertEqual(m.best([a,b,bad])['energy_hartree'],-2)
        self.assertIsNone(m.best([bad])['energy_hartree'])
        self.assertEqual(m.best([bad])['status'],'failed')

    def test_resume_and_config(self):
        with tempfile.TemporaryDirectory() as t, contextlib.redirect_stdout(io.StringIO()):
            out=Path(t)/'run'; a=self.args('--molecules','H2','--methods','RHF','UHF'); seen=[]
            def calc(c):
                seen.append(c)
                if len(seen)==2: raise KeyboardInterrupt
                return self.fake(c)
            with self.assertRaises(KeyboardInterrupt): m.run(out,a,{},calc)
            self.assertEqual(len(list((out/'checkpoints').glob('case_*.json'))),1)
            a.resume=True; seen=[]
            self.assertEqual(m.run(out,a,{},lambda c:(seen.append(c) or self.fake(c))),0)
            self.assertEqual(len(seen),1); self.assertEqual(seen[0][-1],'UHF')
            with (out/'energies.csv').open() as f: self.assertEqual(len(list(csv.DictReader(f))),2)
            a.grid_level=4
            with self.assertRaises(ValueError): m.run(out,a,{},self.fake)

    def test_checkpoint_identity(self):
        with tempfile.TemporaryDirectory() as t, contextlib.redirect_stdout(io.StringIO()):
            out=Path(t)/'run'; a=self.args('--molecules','H2','--methods','RHF'); m.run(out,a,{},self.fake)
            p=out/'checkpoints/case_000000.json'; d=json.loads(p.read_text()); d['case'][0]='CO'; p.write_text(json.dumps(d)); a.resume=True
            with self.assertRaises(ValueError): m.run(out,a,{},self.fake)

    def test_evaluate_with_fake_backend(self):
        class FakeMF:
            def __init__(self,mol):
                self.mol=mol; self.grids=SimpleNamespace(); self.mo_coeff=[1]; self.e_tot=-2.; self.mo_energy=[-1.,.2]; self.mo_occ=[2.,0.]; self.converged=False
            def kernel(self,dm0=None): self.converged=dm0 is not None
            def make_rdm1(self): return [1]
            def newton(self): return self
            def spin_square(self): return (0.,1.)
            def dip_moment(self,**kw): return (0.,0.,0.)
        gto=SimpleNamespace(M=lambda **kw:kw); backend=SimpleNamespace(RHF=FakeMF)
        a=self.args('--molecules','H2','--methods','RHF','--guesses','atom'); c=m.cases(a)[0]
        rows=m.evaluate(c,a,gto,backend,backend,27.2)
        self.assertEqual([r['stage'] for r in rows],['scf','newton']); self.assertEqual(rows[0]['status'],'not_converged'); self.assertEqual(rows[1]['status'],'converged')
        self.assertAlmostEqual(rows[1]['orbital_gap_ev'],32.64); self.assertEqual(rows[1]['dipole_debye'],0.)

if __name__=='__main__': unittest.main()
