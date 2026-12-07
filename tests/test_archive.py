"""Lightweight tests that do not require PySCF or run expensive simulations."""
import ast
import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


class ArchiveTests(unittest.TestCase):
    def test_reference_checksums(self):
        checksums = json.loads((ROOT / 'docs/reference_data_sha256.json').read_text())
        self.assertEqual(len(checksums), 10)
        for name, digest in checksums.items():
            with self.subTest(file=name):
                self.assertEqual(hashlib.sha256((ROOT / name).read_bytes()).hexdigest(), digest)

    def test_script_syntax(self):
        scripts = list((ROOT / 'benchmarks').rglob('*.py')) + list((ROOT / 'crystals').rglob('*.py'))
        self.assertEqual(len(scripts), 14)
        for script in scripts:
            with self.subTest(file=script.name):
                ast.parse(script.read_text(encoding='utf-8'), filename=str(script))


if __name__ == '__main__':
    unittest.main()
