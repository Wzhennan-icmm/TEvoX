"""Checks for donor support, independent projections and block search."""
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
import tevox_continuity as c


class Continuity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.build = tempfile.TemporaryDirectory()
        cls.scanner = Path(cls.build.name)/'scan'
        subprocess.run(['c++','-std=c++17','-O2',ROOT/'scripts/tevox_continuity_scan.cpp',
                        '-o',cls.scanner],check=True)

    @classmethod
    def tearDownClass(cls):
        cls.build.cleanup()

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.p = Path(tmp.name)
        rng = random.Random(1914)
        s = self.seq = ''.join(rng.choices('ACGT',k=480))
        self.donors = [['k',g,s[:220],s[220:]] for g in ('a','b','c')]
        self.targets = [['k','normal','chr',700,'+',s],['k','reverse','chr',700,'-',s],
                        ['k','broken','chr',0,'+',s[:220]+s[40:140]+s[220:]],
                        ['k','duplicate','chr',0,'+',s+s]]
        self.a = self.p/'donors.tsv'
        self.b = self.p/'targets.tsv'

    def write(self):
        c.write(self.a,c.DONORS,self.donors)
        c.write(self.b,c.WINDOWS,self.targets)

    def run_tool(self):
        self.write()
        out = self.p/'out'
        subprocess.check_output([sys.executable,'-B',c.__file__,'--donors',self.a,'--windows',self.b,
                                 '--scanner',self.scanner,'--draws','99','--output',out],text=True)
        return out

    def test_orientation_and_breaks(self):
        out = self.run_tool()
        data = {r['target']:r for r in c.table(out/'summary.tsv',c.SUMMARY)}
        self.assertEqual(data['normal']['candidate'],'920')
        self.assertEqual(data['reverse']['candidate'],'960')
        self.assertEqual(data['normal']['context_error'],'0')
        self.assertEqual(data['normal']['direct'],'64')
        self.assertEqual(data['normal']['left'],'144')
        self.assertEqual(data['normal']['adjusted'],'0.04')
        self.assertEqual(data['reverse']['decision'],'LOCAL_REVIEW')
        self.assertNotEqual(data['broken']['decision'],'LOCAL_REVIEW')
        self.assertEqual(data['duplicate']['decision'],'AMBIGUOUS')
        sub = self.p/'replay'
        subprocess.check_output([sys.executable,'-B',c.__file__,'--replay',out,'--output',sub])
        self.assertEqual((sub/'summary.tsv').read_bytes(),(out/'summary.tsv').read_bytes())

    def test_packed_direct_matches(self):
        self.targets = self.targets[:1]
        rng = random.Random(511)
        for r in self.donors:
            for i in (2,3):
                r[i] = ''.join(a if rng.random()>.2 else rng.choice('ACGT') for a in r[i])
        out = self.run_tool()
        obs = next(c.table(out/'summary.tsv',c.SUMMARY))
        j = int(obs['candidate'])-700
        sample = self.seq[j-32:j+32]
        direct = [sum(x==y for x,y in zip(sample,l[-32:]+r[:32])) for k,g,l,r in self.donors]
        self.assertEqual(int(obs['direct']),sorted(direct)[-2])

    def test_replay_validation(self):
        out = self.run_tool()
        data = list(c.table(out/'features.tsv',c.FIELDS))
        for col,v in [('draws','100'),('panel','3'),('core_support','4'),('cut','0'),('ge','100')]:
            x = [dict(r) for r in data]
            x[0][col]=v
            c.write(out/'features.tsv',c.FIELDS,[list(r.values()) for r in x])
            with self.assertRaises(ValueError):
                c.replay(out)

    def test_input_guards(self):
        for field,val in [(1,'a'),(5,'A'*168+'N'),(5,'A'*167),(4,'.'),(3,-1)]:
            original = self.targets[0][field]
            self.targets[0][field]=val
            self.write()
            with self.assertRaises(ValueError):
                list(c.prepare(self.a,self.b,99))
            self.targets[0][field]=original
        self.donors[0][2]='A'*83
        self.write()
        with self.assertRaises(ValueError):
            list(c.prepare(self.a,self.b,99))

    def test_independent_gates(self):
        out = self.run_tool()
        obs = next(x for x in c.table(out/'features.tsv',c.FIELDS) if x['target']=='normal')
        c.validate(obs,4)
        for name,val,expected in [('gain',11,'SPLIT'),('before',180,'SHIFT'),('outer',209,'CONTEXT'),
                                  ('ge',4,'BACKGROUND'),('panel',6,'UNDERPOWERED'),
                                  ('core_support',1,'WEAK_CORE')]:
            record = dict(obs)
            record[name]=val
            self.assertEqual(c.evaluate(record)[-1],expected)


if __name__=='__main__':
    unittest.main()
