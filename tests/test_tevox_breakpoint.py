"""Tests of breakpoint transfer, alternative models and sequence-free replay."""
from pathlib import Path
import csv
import random
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
import tevox_breakpoint as bp


def panel(delta=0,reverse=False,tsd=False,replace=0):
    rnd = random.Random(409)
    def dna(n):
        return ''.join(rnd.choices('ACGT',k=n))
    host = dna(89)+'TA'+dna(89)
    # Place the event immediately after TA, with flanking bases chosen
    # independently of the gap. Coordinates here refer to the oriented window.
    rows = [[s,'short',g,'ctg',10,'+',100,100,host] for s,g in [('A','a'),('B','b'),('C','b')]]
    segment = dna(80)
    if tsd:
        segment+='TA'
    for s,x in [('X',91),('Y',91+delta)]:
        seq = host[:x]+segment+host[x+replace:]
        z = '-' if reverse and s=='Y' else '+'
        a,b = x+2,x+len(segment)-2
        if z=='-':
            a,b = len(seq)-b,len(seq)-a
        rows.append([s,'long',s,'ctg',10,z,10+a,10+b,seq])
    return rows


class Checks(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.d = Path(self.tmp.name)
        self.src = self.d/'source.tsv'

    def fit(self,data):
        bp.write(self.src,bp.INPUT,data)
        bp.generate(self.src,self.d,60,16)
        bp.score(self.d)
        return list(bp.load(self.d/'fits.tsv',bp.FITS))[0]

    def test_shared_cut_and_negative_orientation(self):
        r = self.fit(panel(reverse=True))
        self.assertEqual(r['loss'],'0')
        self.assertIn(101,bp.indices(r['best_cut']))
        rows = list(bp.load(self.d/'bounds.tsv',bp.BOUNDS))
        y = next(t for t in rows if t['carrier']=='Y' and t['cut']=='101')
        self.assertEqual((y['starts'],y['ends']),('99','179'))

    def test_adjacent_independent_insertions(self):
        r = self.fit(panel(delta=10))
        self.assertGreater(int(r['loss']),0)
        self.assertNotEqual(r['status'],'COMMON_OPTIMUM')

    def test_ta_sliding(self):
        r = self.fit(panel(tsd=True))
        self.assertTrue({99,100,101}<=set(bp.indices(r['best_cut'])))
        self.assertIn('TIED_CUT',r['status'])
        tag = [a for a in bp.load(self.d/'bounds.tsv',bp.BOUNDS) if a['cut']=='100']
        self.assertTrue(all(a['both_TA']=='1' for a in tag))
        self.assertGreaterEqual(len(tag),2)

    def test_short_replacement(self):
        self.fit(panel(replace=8))
        with (self.d/'replacement.tsv').open() as f:
            rows = list(csv.DictReader(f,delimiter='\t'))
        alt = [int(t['gain_after_one_gap']) for t in rows if t['span']=='8']
        self.assertGreater(max(alt),0)

    def test_ambiguous_host_register(self):
        p = [([1,1],[1,1]),([1,1],[1,0])]
        self.assertFalse(bp.transfer(p))

    def test_validation(self):
        for i,x in [(1,'unrecognized'),(5,'?'),(6,-1),(8,'A'*90),(8,'N'*180)]:
            rows = panel()
            rows[0][i] = x
            with self.assertRaises(ValueError):
                self.fit(rows)
        with self.assertRaises(ValueError):
            self.fit(panel()[1:])

    def test_cli_and_replay(self):
        bp.write(self.src,bp.INPUT,panel())
        cmd = [sys.executable,'-B',ROOT/'scripts/tevox_breakpoint.py']
        subprocess.check_output(cmd+['--windows',self.src,'--flank','60','--radius','16',
                                     '--output',self.d/'data'])
        subprocess.check_output(cmd+['--replay',self.d/'data','--output',self.d/'replay'])
        for f in (self.d/'data').glob('*.tsv'):
            self.assertEqual(f.read_bytes(),(self.d/'replay'/f.name).read_bytes())
        x = self.d/'data/features.tsv'
        x.write_text(x.read_text()+x.read_text().splitlines()[1]+'\n')
        with self.assertRaises(ValueError):
            bp.score(self.d/'data')


if __name__=='__main__':
    unittest.main()
