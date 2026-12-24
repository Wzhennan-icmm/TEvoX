"""Ancestral mosaic alignment, lineage corroboration, host context and replay."""
from collections import defaultdict
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'scripts'))
import tevox_mosaic as mo


def samples(items):
    return {str(i):(g,'A'*120,b,'T'*120) for i,(g,b) in enumerate(items)}


def fixture():
    ids = {('joint','-'):'J'}
    qmap = {'J':(50,'-',(),'2'*50)}
    hits = defaultdict(list)
    hit = mo.Hit('TE',False,'-',0,50,10,60,72,1e-9,90,4.2,{i:59-i for i in range(50)})
    hits['J'] = [hit]
    for sample in ['A','B']:
        ids['native',sample] = sample
        ids['host',sample] = sample+'H'
        qmap[sample] = (50,sample,tuple(range(50)),'-')
        qmap[sample+'H'] = (290,sample,(),'-')
        hits[sample] = [hit._replace(evalue=0.002)]
    return ids,qmap,hits


def state(args):
    return mo.evaluate('x',*args)[0][1]


class Columns(unittest.TestCase):
    def test_indel_trace(self):
        rng = random.Random(914)
        for _ in range(100):
            pivot,q = (''.join(rng.choices('ACGT',k=rng.randrange(1,25))) for _ in range(2))
            cells,extra = mo.align(pivot,q)
            self.assertEqual(len(cells),len(pivot))
            order = []
            for i,j in enumerate(cells+[None]):
                order.extend(extra.get(i,[]))
                if j is not None:
                    order.append(j)
            self.assertEqual(order,list(range(len(q))))

    def test_definite_gap(self):
        cells,extra = mo.align('AAAGGGTTC','AAATTC')
        self.assertEqual(cells,[0,1,2,None,None,None,3,4,5])
        self.assertEqual(extra,{})
        cells,extra = mo.align('AAATTC','AAAGGGTTC')
        self.assertEqual(extra,{3:[3,4,5]})

    def test_gap_fill_without_library(self):
        seq,support,maps = mo.reconstruct(samples([('a','AAAGGGTTC'),('b','AAATTC')]))
        self.assertEqual(seq,'AAAGGGTTC')
        self.assertEqual(support,'222111222')
        self.assertEqual(maps['1'],[0,1,2,6,7,8])

    def test_tie_in_related_group(self):
        data = samples([('a','AAAGACT'),('a','AAACACT'),('b','AAAGACT')])
        self.assertEqual(mo.reconstruct(data)[:2],('AAANACT','2220222'))

    def test_cannot_overvote(self):
        data = samples([('x','ACGT')]*10+[('y','ACCT'),('z','ACCT')])
        self.assertEqual(mo.reconstruct(data)[:2],('ACCT','2222'))
        single = samples([('x','ACGT')]*10)
        self.assertEqual(mo.reconstruct(single)[1],'1111')

    def test_reject_incompatible(self):
        seq,support,maps = mo.reconstruct(samples([('A','AAAACCC'),('B','GGGG')]))
        self.assertEqual(maps['1'],[-1]*4)
        self.assertNotIn('2',support)

    def test_reverse_hsp(self):
        r = ['q','subject','7','1','7','20','14','44','0.01','79','8','ACG-ACGT','TAAT-AAA']
        self.assertEqual(list(mo.registers(r)),['0:19','1:18','2:17','4:15','5:14','6:13'])
        r[3],r[4] = '7','1'
        self.assertEqual(list(mo.registers(r))[0],'6:19')

    def test_entropy(self):
        self.assertEqual(mo.complexity('AAA-N-TTT'),1.)
        self.assertEqual(mo.complexity('ANCG'),0.)


class Filters(unittest.TestCase):
    def test_two_groups(self):
        x = fixture()
        self.assertEqual(state(x),'HOMOLOGY_REVIEW')
        x[2]['B'].clear()
        self.assertEqual(state(x),'NO_CONFIRMATION')

    def test_register_or_direction(self):
        for changes in [dict(strand='+'),dict(register={i:65-i for i in range(50)})]:
            x = fixture()
            x[2]['B'][0] = x[2]['B'][0]._replace(**changes)
            self.assertEqual(state(x),'NO_CONFIRMATION')

    def test_dual_veto_and_host(self):
        x = fixture()
        h = x[2]['J'][0]
        x[2]['AH'] = [h._replace(qs=95,qe=150)]
        self.assertEqual(state(x),'CROSSES_BOUNDARY')
        x[2]['A'].append(h._replace(ref='EX',excluded=True))
        self.assertEqual(state(x),'EXCLUDED')

    def test_equivalent_and_competing(self):
        x = fixture()
        h = x[2]['J'][0]
        x[2]['J'].append(h)
        self.assertEqual(state(x),'HOMOLOGY_REVIEW')
        for changes in [dict(ref='OTHER'),dict(strand='+'),dict(register={i:90-i for i in range(50)})]:
            x[2]['J'][1] = h._replace(bits=64,**changes)
            self.assertEqual(state(x),'COMPETING')
        x[2]['J'][1] = h._replace(bits=63,ref='ALT')
        self.assertEqual(state(x),'HOMOLOGY_REVIEW')

    def test_scarce_secure_columns(self):
        x = fixture()
        x[1]['J'] = (50,'-',(),'2'*23+'1'*27)
        self.assertEqual(state(x),'UNSUPPORTED_COLUMNS')

    def test_validate_and_replay(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            f = d/'alleles.tsv'
            seq = ['x','A','a','A'*120,'ACGT','G'*120]
            mo.write(f,mo.ALLELES,[seq,seq])
            with self.assertRaises(ValueError):
                mo.alleles(f)
            mo.write(f,mo.ALLELES,[seq,['x','B','b',*seq[3:]]])
            mo.queries(mo.alleles(f),d,d)
            mo.write(d/'hits.tsv',mo.HITS,[])
            self.assertEqual(mo.score(d),{'SHORT':1})
            cmd = [sys.executable,'-B',str(ROOT/'scripts/tevox_mosaic.py'),'--replay',str(d),
                   '--output',str(d/'rerun')]
            subprocess.run(cmd,check=True,capture_output=True)
            self.assertEqual((d/'summary.tsv').read_bytes(),(d/'rerun/summary.tsv').read_bytes())
            self.assertNotEqual(subprocess.run(cmd,capture_output=True).returncode,0)
            path = d/'queries.tsv'
            path.write_text(path.read_text().replace('0,1,2,3','0,2,1,3'))
            with self.assertRaises(ValueError):
                mo.score(d)


if __name__=='__main__':
    unittest.main()
