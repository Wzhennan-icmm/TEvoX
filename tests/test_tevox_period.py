"""Joint phase randomization, abstention and source-free audit."""
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
import tevox_period as p


class Conditional(unittest.TestCase):
    def test_lags_and_replicates(self):
        motif = 'AAGCTC'*5
        self.assertEqual(p.rate(motif)[:2],(6,1.0))
        self.assertFalse(p.rate('A'*30)[2])
        self.assertFalse(p.rate('N'+motif)[2])
        a = ('g','',motif,'')
        def obs(b,ref):
            return dict(zip(p.OBS,p.observe('y',{'1':a,'2':b},ref,False)))
        self.assertEqual(obs(a,'')['matched_lags'],'.')
        self.assertEqual(obs(a,motif)['matched_lags'],'6')
        self.assertEqual(obs(('h',*a[1:]),'')['matched_lags'],'6')
        short = 'AACCTCGAGT'*2+'AACC'
        self.assertNotIn(10,p.rate(short)[2])
        self.assertIn(10,p.rate(short,2)[2])

    def test_orbits_and_resolution(self):
        self.assertEqual(p.orbit([(1,)]*8,2,99),1)
        self.assertEqual(p.orbit([(i,) for i in range(8)],2,9999),24**2)
        self.assertEqual(p.orbit([(i,) for i in range(8)],2,100),100)
        self.assertEqual(p.order({1:65536,2:199},10),[])
        self.assertEqual(p.order({1:65536,2:200},10),[2,1])
        self.assertEqual(p.order({1:100000},3277),[])

    def test_first_tie_threshold_and_incomplete_draws(self):
        r = dict(size='9',reference='r',family='f',decision='UNAUDITED',p_adjusted='.01')
        obs = dict(matched_lags='.',two_unit_lags='.',diagnostic='0')
        ranks = {k:dict(draws='1023',ge='0',orbit_capped='576',cap='1023') for k in [1,2,3]}
        def row():
            return dict(zip(p.HEAD,p.evaluate('x',r,ranks,obs,10)))
        ranks[3].update(draws='200',ge='1')
        self.assertEqual(row()['disposition'],'UNAUDITED')
        obs['two_unit_lags']='7'
        self.assertEqual(row()['review_class'],'REPEAT_UNRESOLVED')
        self.assertEqual(row()['three_unit'],'UNAUDITED')
        ranks[3].update(draws='199')
        with self.assertRaisesRegex(ValueError,'unexpected draws'):
            row()
        for k in [1,2]:
            ranks[k].update(draws='.',ge='.')
        self.assertEqual(row()['bound'],'LOWER')
        self.assertEqual(row()['disposition'],'REPEAT_COMPATIBLE')
        ranks[3].update(draws='.',ge='.',orbit_capped='1')
        self.assertEqual(row()['disposition'],'UNDERPOWERED')
        r['decision']='COMPETING'
        obs['diagnostic']='1'
        self.assertEqual(row()['disposition'],'UPSTREAM_STOP')
        del ranks[2]
        with self.assertRaisesRegex(ValueError,'incomplete period set'):
            row()


class Scanner(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cc = os.environ.get('CXX','c++')
        if not shutil.which(cc):
            raise unittest.SkipTest('C++ compiler unavailable')
        cls.tmp = tempfile.TemporaryDirectory()
        cls.d = Path(cls.tmp.name)
        for name in ('ultrashort','period'):
            subprocess.run([cc,'-O2','-std=c++17',ROOT/f'scripts/tevox_{name}_scan.cpp',
                            '-o',cls.d/name],check=True)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_preserved_tie_stops(self):
        q = 'ACG'*8
        w = ' '.join(str(v) for b in q for v in p.u.column([b,b]))
        data = f'F r 0 {q} 0 0\nQ a 24 99 20 2 {w} 3 23 1 45\n'
        output = subprocess.check_output([self.d/'period'],input=data,text=True)
        self.assertEqual(output.splitlines()[1:],['P a 3 1 1'])

    def test_live_replay_and_reject_stale(self):
        d = self.d
        q = 'ACGAGTGACCCACTGATGATAGACTACGGAAACTGACTTC'
        ref = q.translate(str.maketrans('ACGT','TGCA'))[::-1]
        (d/'ref.fa').write_text('>rep\n'+ref+'\n')
        (d/'exclude').write_text('')
        p.write(d/'members.tsv','reference family strand size excluded sha256'.split(),
                [['rep','rep','+',1,0,p.u.mo.digest(ref)]])
        p.write(d/'a.tsv',p.u.mo.ALLELES,[['locus',g,g,'A'*120,q,'C'*120] for g in 'ab'])
        raw = ['--alleles',d/'a.tsv','--library',d/'ref.fa','--exclude-refs',d/'exclude',
               '--families',d/'members.tsv']
        def command(name):
            return [sys.executable,'-B',ROOT/f'scripts/tevox_{name}.py']
        subprocess.check_output(command('ultrashort')+raw+['--scanner',d/'ultrashort','--output',d/'base'])
        subprocess.check_output(command('period')+raw+['--scanner',d/'period','--ultrashort',d/'base',
                                                      '--output',d/'live'])
        replay = command('period')+['--replay',d/'live','--output']
        subprocess.check_output(replay+[d/'copy'])
        self.assertEqual((d/'live/summary.tsv').read_bytes(),(d/'copy/summary.tsv').read_bytes())
        r, = p.table(d/'live/summary.tsv')
        self.assertEqual((r['periods'],r['original'],r['disposition']),('12','UNAUDITED','UNAUDITED'))
        path = d/'live/periods.tsv'
        path.write_text(path.read_text()+path.read_text().splitlines()[1]+'\n')
        fail = subprocess.run(replay+[d/'bad'],capture_output=True,text=True)
        self.assertNotEqual(fail.returncode,0)
        self.assertIn('duplicate',fail.stderr)
        self.assertFalse((d/'bad').exists())


if __name__=='__main__':
    unittest.main()
