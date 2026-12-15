"""Pipeline tests; no electronic structure calculations required."""
import json
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

from test_atomic_ionization import hydrogen
import run_benchmark as pipe


class PipelineTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.src = Path(self.tmp.name)/'energies.csv'
        hydrogen().to_csv(self.src,index=False)

    def test_end_to_end(self):
        original = self.src.read_bytes()
        out = pipe.analyze(self.src,'test')
        manifest = json.loads((out/'pipeline.json').read_text())
        self.assertEqual(manifest['status'],'completed')
        self.assertEqual(len(manifest['stages']),3)
        self.assertTrue((out/'benchmark'/'coverage.csv').is_file())
        self.assertIn('unavailable', (out/'ionization'/'ionization.csv').read_text())
        self.assertEqual(self.src.read_bytes(),original)
        self.assertEqual((out/'source'/'energies.csv').read_bytes(),original)
        with self.assertRaises(FileExistsError):
            pipe.analyze(self.src,'test')

    def test_failure_stops_downstream(self):
        with patch.object(pipe,'invoke',side_effect=subprocess.CalledProcessError(2,['fit'])) as call:
            with self.assertRaises(subprocess.CalledProcessError):
                pipe.analyze(self.src,'failure')
            self.assertEqual(call.call_count,1)
        meta = json.loads((self.src.parent/'analyses/failure/pipeline.json').read_text())
        self.assertEqual(meta['status'],'failed')
        self.assertEqual(meta['stages'][0]['status'],'failed')

    def test_incomplete_rejected(self):
        data = hydrogen().iloc[:-1].to_csv(index=False).encode()
        meta = {'settings':{'atoms':['H'],'bases':['cc-pVDZ','cc-pVTZ','cc-pVQZ','cc-pV5Z'],'methods':['UHF']}}
        with self.assertRaisesRegex(ValueError,'Incomplete'):
            pipe.validate_source(data,meta)

    def test_empty_rejected(self):
        with self.assertRaisesRegex(ValueError,'No SCF'):
            pipe.validate_source(b'atom,charge,basis,method,status\n',None)

    def test_run_failure_no_analysis(self):
        with patch.object(pipe,'invoke',side_effect=subprocess.CalledProcessError(1,['calculate'])) as call, patch.object(pipe,'analyze') as analyze:
            self.assertEqual(pipe.main(['run','--analysis-name','test','--run-name','pilot']),1)
            self.assertEqual(call.call_count,1)
            analyze.assert_not_called()

    def test_invalid_name(self):
        with self.assertRaises(ValueError):
            pipe.analyze(self.src,'../escape')

    def test_run_forwards_resume(self):
        with patch.object(pipe,'invoke') as call, patch.object(pipe,'analyze') as analyze:
            self.assertEqual(pipe.main(['run','--analysis-name','test','--run-name','pilot','--resume','--atoms','H']),0)
            self.assertIn('--resume',call.call_args.args[1])
            self.assertEqual(analyze.call_args.args[0].parent.name,'pilot')
