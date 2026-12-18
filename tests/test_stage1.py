"""Run with python -m unittest discover -s tests -p test_stage1.py."""
import csv
import json
from pathlib import Path
from types import SimpleNamespace
import os
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
CODE = ROOT / 'tools/stage1'
sys.path.insert(0, str(CODE))
import compare
from metrics import FIELDS, _groups
from prepare import prepare
from protocol import protocol


class Stage1(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.aa = self.root / 'aa'
        self.hy = self.root / 'hybrid'
        self.dest = self.root / 'comparison'

    def test_paired_sources_and_indices(self):
        source = ROOT / 'cases/single_sema'
        manifest = json.loads((source / 'manifest.json').read_text())
        a = prepare('aa', source, self.aa)
        b = prepare('hybrid', source, self.hy)
        for k in ('solute_sha256', 'source_sha256', 'box_nm'):
            self.assertEqual(a[k], b[k])
        self.assertEqual((a['sites'], b['sites']), (17999, 6874))
        self.assertAlmostEqual(a['volume_nm3'], 183.2854, places=3)
        for folder, info in ((self.aa, a), (self.hy, b)):
            top = (folder / 'topol.top').read_text()
            self.assertNotIn('EPW', top)
            self.assertIn('0.2439280690', top)
            self.assertEqual('NaW OW 1' in top, folder == self.hy)
            self.assertEqual('WT4 377' in top, folder == self.hy)
            counts = info['molecules']
            self.assertEqual(counts['Na+'] + counts.get('NaW', 0), 20)
            self.assertEqual(counts['Cl-'] + counts.get('ClW', 0), 16)
            groups = _groups(top)
            self.assertEqual(len(groups['Semaglutide']), 578)
            self.assertEqual(len(groups['C18']), 53)
            self.assertEqual(groups['Ends'], [294, 311])
            for name, key in [('C18_heavy', 'tail_atom_indices'), ('Peptide_heavy', 'peptide_atom_indices')]:
                self.assertEqual(groups[name], [i + 1 for i in manifest[key]])
            self.assertEqual(groups['Backbone31'], [r[k] + 1 for r in manifest['peptide_backbone']
                                                   for k in ('N', 'CA', 'C', 'O')])

    def test_protocol(self):
        args = SimpleNamespace(nvt_ps=100, npt_ps=500, production_ns=1, seed=1729, stride_ps=2, discard_ps=0)
        mdps = protocol(args)
        for name, text in mdps.items():
            m = dict(line.replace(' ', '').split('=') for line in text.splitlines())
            self.assertEqual(m['rcoulomb'], '1.2')
            self.assertEqual(m['rvdw'], '1.2')
            self.assertEqual(m['coulombtype'], 'PME')
            self.assertEqual('define' in m, name in ('nvt', 'npt'))
            if name != 'em':
                self.assertEqual(m['ref-t'], '298.15')
                self.assertEqual(m['dt'], '0.002')
            if name == 'production':
                self.assertEqual(m['nsteps'], '500000')
                self.assertEqual(m['ref-p'], '1.0')
        for stride in (0, .003, 3, 2000):
            args.stride_ps = stride
            with self.assertRaises(ValueError):
                protocol(args)

    def fake_arm(self, model, speed, times=(0, 1, 2), threads=8):
        folder = self.root / model
        (folder / 'analysis').mkdir(parents=True, exist_ok=True)
        (folder / 'summary.json').write_text(json.dumps(dict(model=model, settings=dict(threads=threads),
            performance=dict(ns_per_day=speed, wall_s=100/speed), frames=len(times), hardware={})))
        with (folder / 'analysis/timeseries.csv').open('w', newline='') as out:
            csv.writer(out).writerows([FIELDS] + [[t, 1 + t, .5, 4, 1, 2] for t in times])

    @patch.object(compare, '_plot', side_effect=ImportError)
    def test_comparison_and_rejections(self, plot):
        self.fake_arm('aa', 12)
        self.fake_arm('hybrid', 30)
        result = compare.compare(self.aa, self.hy, self.dest, 1)
        self.assertEqual(result['speedup'], 2.5)
        self.assertEqual(result['metrics']['rg_nm']['aa_mean'], 2.5)
        self.assertEqual(result['metrics']['alpha_helix_fraction']['hybrid_mean'], .5)
        self.assertTrue((self.dest / 'comparison.csv').is_file())
        with self.assertRaises(ValueError):
            compare.compare(self.aa, self.hy, self.dest, 2)
        for args in (dict(threads=4), dict(times=(0, 1, 3)), dict(times=(0, 1, 1))):
            self.fake_arm('hybrid', 30, **args)
            with self.assertRaises(ValueError):
                compare.compare(self.aa, self.hy, self.dest)

    @unittest.skipUnless(os.getenv('STAGE1_TEST_GMX'), 'Set STAGE1_TEST_GMX=1 for real GROMACS')
    def test_gromacs(self):
        opts = ['--nvt-ps', '1', '--npt-ps', '2', '--production-ns', '0.004', '--stride-ps', '0.2']
        for model in ('hybrid', 'aa'):
            subprocess.run([sys.executable, str(CODE / 'run.py'), model, str(self.root), *opts], check=True)
            self.assertEqual(self.dest.exists(), model == 'aa')
        report = json.loads((self.dest / 'comparison.json').read_text())
        self.assertEqual(report['frames'], 21)
        self.assertGreater(report['speedup'], 0)
        self.assertEqual(len(report['metrics']), 6)


if __name__ == '__main__':
    unittest.main()
