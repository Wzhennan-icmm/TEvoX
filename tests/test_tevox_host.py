"""Check the compiled host scanner, data contracts and replay decisions."""
import csv
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
import tevox_host as h


class HostTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.build = tempfile.TemporaryDirectory()
        cls.scanner = Path(cls.build.name)/'scan'
        subprocess.run(['c++','-std=c++17','-O2',ROOT/'scripts/tevox_host_scan.cpp',
                        '-o',cls.scanner],check=True)

    @classmethod
    def tearDownClass(cls):
        cls.build.cleanup()

    def setUp(self):
        d = tempfile.TemporaryDirectory()
        self.addCleanup(d.cleanup)
        self.p = Path(d.name)
        rng = random.Random(2632)
        self.a = ''.join(rng.choices('ACGT',k=187))
        self.donors = [('site',g,self.a[30:78],self.a[78:126]) for g in ('one','two')]
        self.targets = [('site','near','chr',777,'+',self.a),('site','rev','chr',777,'-',self.a),
                        ('site','copy','chr',0,'+',self.a*2),
                        ('site','gap','chr',0,'+',self.a[:78]+'A'*60+self.a[78:])]

    def inputs(self):
        h.write(self.p/'d',h.DONORS,self.donors)
        h.write(self.p/'w',h.WINDOWS,self.targets)
        return self.p/'d',self.p/'w'

    def launch(self):
        d,w = self.inputs()
        subprocess.run([sys.executable,'-B',h.__file__,'--donors',d,'--windows',w,'--draws','99',
                        '--scanner',self.scanner,'--output',self.p/'run'],check=True)
        return self.p/'run'

    def test_coordinates_specificity_and_replay(self):
        p = self.launch()
        q = self.p/'copy'
        with (p/'summary.tsv').open() as f:
            records = {r['target']:r for r in csv.DictReader(f,delimiter='\t')}
        self.assertEqual(int(records['near']['candidate']),777+78)
        self.assertEqual(int(records['rev']['candidate']),777+187-78)
        for name in ('near','rev'):
            self.assertEqual(records[name]['decision'],'LOCAL_REVIEW')
            self.assertEqual(float(records[name]['adjusted']),.04)
            self.assertEqual(records[name]['shift_error'],'0')
        self.assertEqual(records['copy']['decision'],'AMBIGUOUS')
        self.assertNotEqual(records['gap']['decision'],'LOCAL_REVIEW')
        subprocess.run([sys.executable,'-B',h.__file__,'--replay',p,'--output',q],check=True)
        self.assertEqual((p/'summary.tsv').read_bytes(),(q/'summary.tsv').read_bytes())

    def test_masked_or_self_window(self):
        for name,seq in [('test',self.a+'N'),('one',self.a),('test',self.a[:99])]:
            self.targets = [('site',name,'chr',0,'+',seq)]
            with self.assertRaises(ValueError):
                list(h.prepare(*self.inputs(),99))

    def test_duplicate_species(self):
        self.donors.append(self.donors[0])
        with self.assertRaises(ValueError):
            list(h.prepare(*self.inputs(),99))

    def test_invalid_evidence(self):
        p = self.launch()
        f = p/'features.tsv'
        lines = f.read_text().splitlines(keepends=True)
        for broken in (lines[:-1],lines+lines[1:2],lines[:-3],
                       [x.replace('\t99\t','\t101\t') for x in lines[:4]]+lines[4:]):
            f.write_text(''.join(broken))
            with self.assertRaises(ValueError):
                h.replay(p)


if __name__=='__main__':
    unittest.main()
