"""Regression tests for matched finite-basis and screened CBS ionization."""
import json
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd

ATOMS_DIR = Path(__file__).resolve().parents[1]/'benchmarks/atoms'
sys.path.insert(0, str(ATOMS_DIR))
import ionization as ion
import plot_ionization as plot
import fit_basis as fit


def hydrogen():
    values = [-0.49927840341958307,-0.49980981130184265,-0.4999455685829876,-0.49999453515889797]
    return pd.DataFrame([dict(atom='H',charge=q,spin=1-q,basis=b,method='UHF',
        solver='UHF' if q==0 else 'analytic',status='converged',energy_hartree=e if q==0 else 0.)
        for b,e in zip(ion.BASES,values) for q in (0,1)])


class IonizationTests(unittest.TestCase):
    def test_finite_delta(self):
        rows = ion.analyze(hydrogen()).set_index('estimate')
        self.assertAlmostEqual(rows.loc['cc-pVDZ','ionization_hartree'],0.49927840341958307)
        self.assertAlmostEqual(rows.loc['cc-pV5Z','ionization_ev'],0.49999453515889797*ion.HARTREE_EV)
        self.assertEqual(rows.loc['largest_basis','basis'],'cc-pV5Z')
        self.assertEqual(rows.loc['CBS','status'],'unavailable')

    def test_mismatched_bases(self):
        data = hydrogen().query("not (charge == 1 and basis == 'cc-pV5Z')")
        rows = ion.analyze(data).set_index('estimate')
        self.assertEqual(rows.loc['cc-pV5Z','status'],'unavailable')
        self.assertEqual(rows.loc['largest_basis','basis'],'cc-pVQZ')
        self.assertTrue(np.isnan(rows.loc['cc-pV5Z','ionization_ev']))

    def test_failed_state(self):
        data = hydrogen()
        data.loc[data.charge == 1,'status'] = 'failed'
        rows = ion.analyze(data)
        self.assertTrue((rows.status == 'unavailable').all())

    def test_rejected_hydrogen_cbs(self):
        data = hydrogen()
        fits = fit.analyze(data)
        self.assertEqual(fits.loc[fits.charge == 0,'status'].iloc[0],'rejected')
        cbs = ion.analyze(data,fits).set_index('estimate').loc['CBS']
        self.assertEqual(cbs.status,'unavailable')
        self.assertTrue(pd.isna(cbs.ionization_ev))
        self.assertIn('rejected',cbs.reason)

    def test_accepted_and_analytic_pair(self):
        data = hydrogen()
        fits = fit.analyze(data)
        fits.loc[fits.charge == 0,'status'] = 'accepted'
        fits.loc[fits.charge == 0,'energy_cbs_hartree'] = -0.499999
        result = ion.analyze(data,fits).set_index('estimate').loc['CBS']
        self.assertEqual(result.status,'provisional')
        self.assertAlmostEqual(result.ionization_hartree,0.499999)

    def test_wrong_spin_and_duplicates(self):
        data = hydrogen()
        with self.assertRaises(ValueError):
            ion.analyze(pd.concat([data,data.iloc[:1]]))
        data.loc[data.charge == 0,'spin'] = 3
        with self.assertRaises(ValueError):
            ion.analyze(data)

    def test_modern_metrics_and_coverage(self):
        errors, coverage = plot.compare_modern(ion.analyze(hydrogen()),pd.read_csv(plot.NIST))
        self.assertEqual(len(errors),5)
        self.assertEqual(coverage.query("estimate == 'CBS'").n_available.iloc[0],0)
        self.assertEqual(len(plot.summarize(errors)),5)
        self.assertTrue(plot.matched_cbs_metrics(errors).empty)

    def test_provenance_mismatch(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            src = root/'energies.csv'
            hydrogen().to_csv(src,index=False)
            fits = root/'cbs'/'fits.csv'
            fits.parent.mkdir()
            fit.analyze(hydrogen()).to_csv(fits,index=False)
            (fits.parent/'metadata.json').write_text(json.dumps({'input_sha256':'wrong'}))
            with self.assertRaises(SystemExit):
                ion.main(['--input',str(src),'--fits',str(fits)])
            self.assertFalse((root/'ionization').exists())

    def test_cbs_missing_four_bases(self):
        data = hydrogen()
        fits = fit.analyze(data)
        fits.loc[fits.charge == 0,'status'] = 'accepted'
        fits.loc[fits.charge == 0,'energy_cbs_hartree'] = -0.499999
        with self.assertRaises(ValueError):
            ion.analyze(data.query("basis != 'cc-pV5Z'"),fits)

    def test_nonpositive_is_excluded(self):
        data = hydrogen()
        data.loc[data.charge == 0,'energy_hartree'] = 0.1
        rows = ion.analyze(data)
        self.assertEqual(rows.query("estimate == 'cc-pVDZ'").status.iloc[0],'nonpositive')
        errors, coverage = plot.compare_modern(rows,pd.read_csv(plot.NIST))
        self.assertTrue(errors.empty)
        self.assertTrue((coverage.n_available == 0).all())
