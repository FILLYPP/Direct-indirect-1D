import importlib.util
import json
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import Mock

import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmarks" / "atoms"))
import audit_scf as audit
import calculate as calc


def state(**kwargs):
    r=dict(atom='H',charge='0',basis='cc-pVDZ',method='UHF',spin='1',solver='UHF',guess='atom',stage='scf',status='converged',energy_hartree='-0.499',energy_ev='-13.57',s2='0.75',target_s2='0.75',spin_excess='0.0',message='')
    return dict(r,**kwargs)


def timing(r):
    return dict((k,r[k]) for k in calc.CASE_FIELDS)|dict(elapsed_seconds='4.2',status='converged')


class AuditTests(unittest.TestCase):
    def test_counts_and_spread(self):
        r=state(); a=[r,state(guess='minao',status='not_converged',energy_hartree='-0.4'),state(guess='minao',stage='newton',energy_hartree='-0.498')]
        d=audit.audit([r],a,[timing(r)],27.211386)[0]
        self.assertEqual((d['n_attempts'],d['n_converged'],d['n_newton'],d['n_failed']),(3,2,1,1))
        self.assertAlmostEqual(d['energy_spread_hartree'],.001)
    def test_single_converged_unknown_spread(self):
        r=state();self.assertIsNone(audit.audit([r],[r],[timing(r)],27.2)[0]['energy_spread_hartree'])
    def test_reject_wrong_selection(self):
        r=state()
        with self.assertRaisesRegex(ValueError,'Invalid selected'):
            audit.audit([r],[r,state(guess='minao',energy_hartree='-0.5')],[timing(r)],27.2)
    def test_missing_timing(self):
        r=state()
        with self.assertRaisesRegex(ValueError,'inventory'): audit.audit([r],[r],[],27.2)
    def test_load_hash_and_cli(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);run=root/'run';run.mkdir();r=state()
            calc.write_csv(run/'energies.csv',calc.FIELDS,[r]);calc.write_csv(run/'attempts.csv',calc.FIELDS,[r])
            from merge_runs import TIMING
            calc.write_csv(run/'timing.csv',TIMING,[timing(r)]);(run/'source_index.csv').write_text('test')
            calc.write_json(run/'metadata.json',dict(kind='merged_scf_runs',settings={},hartree_to_ev=27.2,output_sha256={f.name:audit.digest(f.read_bytes()) for f in run.glob('*.csv')}))
            out=root/'out';argv=['--run',str(run),'--output',str(out)]
            self.assertEqual(audit.main(argv),0);self.assertEqual(json.loads((out/'metadata.json').read_text())['status'],'completed')
            self.assertEqual(audit.main(argv),2)
            (run/'attempts.csv').write_text('tampered')
            with self.assertRaisesRegex(ValueError,'Hash mismatch'): audit.load(run)
    def test_proton(self):
        d=audit.probe(state(atom='H',charge='1',solver='analytic',energy_hartree='0',s2='0'),{},None,None,None)
        self.assertEqual(d['internal_status'],'not_applicable')
    def mocked_probe(self,stable=True,e=-.499,converged=True):
        mf=Mock();mf.converged=converged;mf.e_tot=e;mf.mo_coeff=None if not converged else 'orbitals';mf.spin_square.return_value=(.75,2)
        plain=Mock();plain.stability.return_value=(None,None,stable,None)
        scf=SimpleNamespace(UHF=Mock(side_effect=[mf,plain]));gto=SimpleNamespace(M=Mock())
        d=audit.probe(state(),dict(conv_tol=1e-10,conv_tol_grad=1e-6,max_cycle=150),gto,scf,None)
        if converged:
            self.assertEqual(plain.mo_coeff,mf.mo_coeff)
            plain.stability.assert_called_once_with(internal=True,external=False,return_status=True)
        return d
    def test_stable_match(self):
        d=self.mocked_probe();self.assertTrue(d['energy_spin_match']);self.assertEqual(d['internal_status'],'stable')
    def test_unstable_match(self):
        d=self.mocked_probe(stable=False);self.assertTrue(d['energy_spin_match']);self.assertEqual(d['internal_status'],'unstable')
    def test_stable_mismatch(self):
        d=self.mocked_probe(e=-.5);self.assertFalse(d['energy_spin_match']);self.assertEqual(d['internal_status'],'stable');self.assertIn('rerun',d['message'])
    def test_nonconverged(self):
        self.assertEqual(self.mocked_probe(converged=False)['internal_status'],'scf_failed')
    @unittest.skipUnless(importlib.util.find_spec('pyscf'),'PySCF not installed')
    def test_real_hydrogen(self):
        from pyscf import gto,scf,dft,lib
        lib.num_threads(1)
        r=state(energy_hartree='-0.49927840341958307',guess='1e')
        d=audit.probe(r,dict(conv_tol=1e-10,conv_tol_grad=1e-6,max_cycle=150),gto,scf,dft)
        self.assertEqual(d['internal_status'],'stable',d['message']);self.assertTrue(d['energy_spin_match'])
