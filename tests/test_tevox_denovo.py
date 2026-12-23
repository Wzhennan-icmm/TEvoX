"""Pair competition, assembly identity, controls and non-independence of copies."""
import csv
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'scripts'))
import tevox_denovo as dn


class Filters(unittest.TestCase):
    def test_half_open(self):
        data = {('g','c'):([0,10],[100,100])}
        self.assertTrue(dn.overlaps(data,'g','c',75,76))
        self.assertFalse(dn.overlaps(data,'g','c',100,110))
        self.assertFalse(dn.overlaps(data,'v','c',75,76))
        self.assertTrue(dn.same(0,100,30,130))
        self.assertFalse(dn.same(0,100,31,131))
        self.assertFalse(dn.same(0,100,0,69))

    def test_canonical_host_and_edge(self):
        seq=''.join(random.Random(27).choices('ACGT', k=612))
        a=dn.context(seq.encode(),256,356)
        b=dn.context(dn.rc(seq).encode(),256,356)
        self.assertTrue(dn.shared(a,b))
        self.assertFalse(dn.context(seq.encode(),255,355))
        self.assertFalse(dn.context(b'A'*612,256,356))
        self.assertFalse(dn.context(b'N'+seq.encode()[1:],256,356))

    def test_direct_repeat(self):
        self.assertEqual(dn.duplication(b'AGCCTAAGGCAAGCCTA',6,11),6)
        self.assertEqual(dn.duplication(b'AAAAAAGCAAAAAA',6,8),0)

    def test_family_overlap(self):
        p=dn.partition({'A':[('a','t',20,80)],'B':[('a','t',32,92),('b','u',0,100)],
                        'C':[('b','u',5,104)],'D':[('b','t',20,80)]})
        self.assertEqual(p,{'A':'A','B':'A','C':'A','D':'D'})

    def test_conservative_consensus(self):
        self.assertEqual(dn.consensus([['ACTA','ACTA'],['A-TT','AGTT']]),'ANTN')
        self.assertEqual(dn.consensus([['ACT','ACT'],['ACT','ACC']]),'ACN')

    def test_overflow(self):
        self.assertIsNone(dn.combine([None]*1025,[]))

    def test_nested_masks_and_controls(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'controls'
            p.write_text('a\tdb\t100\t1\t70\t1\t70\t80\t1e-8\t85\t70\n')
            self.assertEqual(dn.controls(p,{'a':'A'*100}),{'a'})
            with self.assertRaises(ValueError):
                dn.controls(p,{'b':'A'*100})
            p.write_text('genome_id\tcontig\tstart\tend\na\tc\t10\t100\na\tc\t20\t30\n')
            self.assertTrue(dn.overlaps(dn.masks(p),'a','c',50,90))


class Screen(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.path=Path(self.tmp.name)
        self.seeds=[['A',g,0,0,1,0,'+',3,3] for g in 'xy']
        self.sites=[['A',g,j,'c',j*70000,j*70000+80,'+','+',120,0,0,1,0,'none',6]
                    for g in 'xy' for j in (1,2)]

    def call(self):
        dn.write(self.path/'sources.tsv',dn.SOURCES,self.seeds)
        dn.write(self.path/'sites.tsv',dn.SITES,self.sites)
        n=dn.decide(self.path)
        with (self.path/'families.tsv').open() as f:
            row=next(csv.DictReader(f,delimiter='\t'))
        return n,row['status'],row['shared_dup_lengths']

    def test_positive(self):
        self.assertEqual(self.call(),(1,'REPEAT_REVIEW','6'))

    def test_no_cross_genome_pooling(self):
        self.sites.pop()
        self.assertEqual(self.call(),(0,'FEW_COPIES','.'))

    def test_site_veto(self):
        for i,reject in ((9,1),(10,1),(11,0),(12,1),(13,'1'),(7,'-')):
            old=self.sites[1][i]
            self.sites[1][i]=reject
            self.assertEqual(self.call(),(0,'FEW_COPIES','.'))
            self.sites[1][i]=old

    def test_focal_veto(self):
        for i,reject,reason in [(2,1,'EXCLUDED'),(3,1,'EXCLUDED'),(4,0,'SOURCE_FLANK'),
                                (5,1,'SATURATED'),(6,'-','SOURCE_PAIR')]:
            old=self.seeds[1][i]
            self.seeds[1][i]=reject
            self.assertEqual(self.call(),(0,reason,'.'))
            self.seeds[1][i]=old

    def test_site_distance(self):
        self.sites[1][4:6]=120080,120160
        self.assertEqual(self.call(),(0,'FEW_COPIES','.'))

    def test_bad_evidence(self):
        self.sites[0][13]='4'
        with self.assertRaises(ValueError):
            self.call()

    def test_roundtrip_from_genomes(self):
        rng=random.Random(477)
        body=''.join(rng.choices('ACGT',k=120))
        args=[sys.executable,'-B',str(ROOT/'scripts/tevox_denovo.py')]
        for g in 'xy':
            dna,hits=self.path/(g+'.fa'),self.path/(g+'.tsv')
            args+=['--assembly',g+'='+str(dna),'--hits',g+'='+str(hits)]
            with dna.open('w') as seq,hits.open('w') as blast:
                for contig in 'abc':
                    sign = (g=='y') != (contig=='c')
                    probe = dn.rc(body) if sign else body
                    print('>'+contig,''.join(rng.choices('ACGT',k=300))+probe+
                          ''.join(rng.choices('ACGT',k=300)),sep='\n',file=seq)
                    for q in 'uv':
                        a,b=(420,301) if sign else (301,420)
                        print(q,contig,120,1,120,a,b,210,'1e-32',100,120,body,body,sep='\t',file=blast)
        for name,lines in [('pairs','locus_id left_id right_id\nA u v\n'),
                           ('positions',' '.join(dn.POSITIONS)+'\nA x a 300 420 +\nA y a 300 420 -\n'),
                           ('mask','genome_id contig start end\n'),('controls','')]:
            path=self.path/name
            path.write_text(lines.replace(' ','\t'))
            args+=['--'+name,str(path)]
        out=self.path/'results'
        subprocess.run(args+['--output',str(out),'--consensus'],check=True,capture_output=True)
        self.assertEqual((out/'consensus.fa').read_text(),'>A\n'+body+'\n')
        replay=self.path/'replayed'
        subprocess.run(args[:3]+['--output',str(replay),'--replay',str(out)],check=True,capture_output=True)
        self.assertEqual((out/'families.tsv').read_bytes(),(replay/'families.tsv').read_bytes())


if __name__=='__main__':
    unittest.main()
