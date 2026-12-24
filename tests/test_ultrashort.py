"""Short profile likelihood, seed extension, vetoes and permutation ranks."""
import csv
import os
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
import tevox_ultrashort as u


class Profiles(unittest.TestCase):
    def test_related_samples_and_disagreement(self):
        def sample(group,base):
            return group,'C'*120,'AGTACT'+base+'TGAT','A'*120
        data={'one':sample('x','A'),'two':sample('y','G')}
        votes,weights=u.profiles(data,False)
        self.assertEqual(weights[6][0],weights[6][2])
        self.assertEqual(weights[6][1],weights[6][3])
        self.assertGreater(weights[6][0],weights[6][1])
        self.assertEqual(u.profiles(dict(data,duplicate=data['one']),False),(votes,weights))
        self.assertEqual(u.column(['N']),(0,0,0,0))

    def test_flags(self):
        row=dict(audit='CLEAR',reference='R',score=4000,runner_score=0,veto_score=0,
                 qe=24,qs=0,size=24,entropy=3.6,aligned_groups=2)
        self.assertEqual(u.decision(row,.01),'HOMOLOGY_REVIEW')
        self.assertEqual(u.decision(row,.06),'BACKGROUND')
        for reason,changes in [
                ('EXCLUDED',dict(audit='EXCLUDED')),
                ('CROSSES_BOUNDARY',dict(audit='CROSSES_BOUNDARY')),
                ('COMPETING',dict(runner_score=3500)),
                ('EXCLUDED_COMPETITOR',dict(veto_score=3500)),
                ('UNCLASSIFIED',dict(reference='test#Unknown')),
                ('UNCONFIRMED',dict(aligned_groups=1)),
                ('UNAUDITED',dict(audit='MISSING')),
                ('LOW_COVERAGE',dict(qe=15)),
                ('LOW_COMPLEXITY',dict(entropy=2.4))]:
            self.assertEqual(u.decision(dict(row,**changes),.01),reason)

    def test_stale_audit(self):
        with tempfile.TemporaryDirectory() as d:
            folder=Path(d)
            data={'k':{'s':('g','A'*120,'T'*22,'C'*120)}}
            u.mo.queries(data,folder,folder)
            u.write(folder/'summary.tsv',u.mo.SUMMARY,
                    [['k','SHORT',1,1,22,0,22,0,'.','.','.',0,0,0,0,0]])
            self.assertEqual(u.audit(folder/'summary.tsv',data),{'k':'CLEAR'})
            data['k']['s']=('g','A'*120,'T'*22,'G'*120)
            with self.assertRaisesRegex(ValueError,'mismatch'):
                u.audit(folder/'summary.tsv',data)


def reverse(seq):
    return seq.translate(str.maketrans('ACGT','TGCA'))[::-1]


def brute(query,seq):
    # Independent enumeration of all ungapped ACGT intervals bearing a seed.
    weights=[u.column([b,b]) for b in query]
    candidates={}
    for strand,body in enumerate([seq,reverse(seq)]):
        for i in range(len(query)):
            for j in range(len(body)):
                run=score=0
                valid=False
                for x,base in enumerate(body[j:],i):
                    if x>=len(query) or base=='N':
                        break
                    score+=weights[x][u.BASES.index(base)]
                    run=run+1 if base==query[x] else 0
                    valid=valid or run>=10
                    if valid:
                        key=(strand,j-i)
                        candidates[key]=max(score,candidates.get(key,0))
    return sorted([0,0]+list(candidates.values()),reverse=True)[:2]


class Scanner(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        compiler=os.environ.get('CXX','c++')
        if not shutil.which(compiler):
            raise unittest.SkipTest('C++ compiler unavailable')
        cls.temp=tempfile.TemporaryDirectory()
        cls.exe=Path(cls.temp.name)/'scan'
        subprocess.run([compiler,'-O2','-std=c++17',str(ROOT/'scripts/tevox_ultrashort_scan.cpp'),
                        '-o',str(cls.exe)],check=True)

    @classmethod
    def tearDownClass(cls):
        cls.temp.cleanup()

    def test_permutation_preserves_dinucleotides_and_columns(self):
        executable=Path(self.temp.name)/'permutation'
        subprocess.run([os.environ.get('CXX','c++'),'-O2','-std=c++17',
                        str(ROOT/'tests/test_ultrashort_permute.cpp'),'-o',str(executable)],check=True)
        subprocess.run([executable],check=True)

    def test_seed_index(self):
        rng=random.Random(61)
        for i in range(5):
            q=''.join(rng.choices(u.BASES,k=24))
            ref='CA'+q[:11]+'T'+q[12:]+'N'+q[6:]+'GG'
            if i%2:
                ref=reverse(ref)
            text='R main 0 '+ref+'\nR other 1 '+q+'\nQ sample 77 24 '
            text+=' '.join(str(x) for b in q for x in u.column([b,b]))+'\n'
            r=subprocess.check_output([self.exe],input=text,text=True).split()
            self.assertEqual(list(map(int,r[1:3])),brute(q,ref))
            self.assertEqual(int(r[3]),24*max(u.column(['A','A'])))

    def test_scan_and_replay(self):
        with tempfile.TemporaryDirectory() as d:
            base=Path(d)
            seq='ACGAGTGACCCACTGATGATAGACTACGGAAACTGACTTC'
            (base/'lib.fa').write_text('>positive\n'+reverse(seq)+'\n>TART_DV\n'+seq+'\n')
            (base/'exclude.txt').write_text('')
            u.write(base/'a.tsv',u.mo.ALLELES,[['locus',g,g,'A'*120,seq,'C'*120] for g in 'ab'])
            args=[sys.executable,'-B',str(ROOT/'scripts/tevox_ultrashort.py')]
            subprocess.check_output(args+['--alleles',base/'a.tsv','--library',base/'lib.fa',
                                          '--exclude-refs',base/'exclude.txt','--scanner',self.exe,
                                          '--output',base/'fresh'])
            subprocess.check_output(args+['--replay',base/'fresh','--output',base/'replayed'])
            summary=base/'fresh/summary.tsv'
            self.assertEqual(summary.read_bytes(),(base/'replayed/summary.tsv').read_bytes())
            with summary.open() as f:
                r,=csv.DictReader(f,delimiter='\t')
            self.assertEqual(r['strand'],'-')
            self.assertEqual(r['decision'],'EXCLUDED_COMPETITOR')
            self.assertEqual(r['veto_ref'],'TART_DV')
            self.assertAlmostEqual(float(r['p']),1/8192)
            r['n_loci']=2
            u.write(base/'features.tsv',u.FIELDS,[[r[k] for k in u.FIELDS]])
            with self.assertRaises(ValueError):
                u.replay(base)


if __name__=='__main__':
    unittest.main()
