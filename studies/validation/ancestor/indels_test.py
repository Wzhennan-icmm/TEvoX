"""Triplet reconciliation, strand-aware EQX gaps, terminal patterns and assembly controls."""
from pathlib import Path
import random
import shutil
import subprocess
import tempfile
import unittest
from indels_pairs import Gap,reconcile,assemble,select
from indels_motifs import motifs,RC
from indels_outgroups import describe


class Triplets(unittest.TestCase):
    def setUp(self):
        self.y=Gap(1,'dm6','X',600,600,'droYak2','Y',900,1000,'+',60,80,200)
        self.e=self.y._replace(genome='droEre1',contig='E',strand='-',row=2)
        self.h=('E',900,1000,'-',85,80,90,215,180,60)

    def test_both_positions(self):
        self.assertTrue(reconcile(self.y,self.e,[self.h]))
        self.assertFalse(reconcile(self.y,self.e._replace(strand='+'),[self.h]))
        self.assertFalse(reconcile(self.y,self.e,[self.h]*2))
        self.assertFalse(reconcile(self.y,self.e._replace(start=617,end=617),[self.h]))

    def test_single_carrier_collision(self):
        x=(self.y._replace(ref='other'),self.e._replace(ref='other',contig='Z'))
        groups=assemble([(self.y,self.e),x])
        self.assertEqual([select(g) for g in groups],['AMBIGUOUS'])
        self.assertEqual(select([(self.y,self.e)]*2),'REUSED_CONTROL')

    def test_independent_polarization(self):
        calls={'suzukii':'J','biarmipes':'J','orena':'F'}
        self.assertEqual(describe(calls,set(calls))[-1],'ONE_GROUP')
        calls['elegans']='J'
        self.assertEqual(describe(calls,set(calls))[-1],'REVIEW')
        calls['eugracilis']='F'
        self.assertEqual(describe(calls,set(calls))[-1],'RETAINED_OR_CONFLICT')

    def test_terminal_tir_and_duplication(self):
        motif=b'ACTAGGGTTA'
        body=motif+b'CGTACTGATCCCTGATC'+motif.translate(RC)[::-1]
        dna=b'C'*20+b'ACGCT'+body+b'ACGCT'+b'T'*20
        self.assertIn(('ACGCT','TIR',-5),motifs(dna,25,25+len(body)+5))
        self.assertEqual(motifs(b'A'*200,20,180),[])


@unittest.skipUnless(shutil.which('c++'),'C++17 compiler unavailable')
class Native(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp=tempfile.TemporaryDirectory()
        cls.directory=Path(cls.tmp.name)
        for name in ('scan','extend','alias'):
            src=Path(__file__).with_name('indels_'+name+'.cpp')
            subprocess.run(['c++','-std=c++17',str(src),'-o',str(cls.directory/name)],check=True)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def execute(self,name,query,*args):
        return subprocess.run([self.directory/name,*args],text=True,input=query,
                              capture_output=True,check=True).stdout.splitlines()

    def test_reverse_compound(self):
        row='q 3000 200 1602 - t 3000 100 1554 1402 1454 60 tp:A:P cg:Z:600=30D2=22D800='
        h=self.execute('scan',row.replace(' ','\t'),'dm6','droYak2')
        self.assertEqual(h[0].split('\t')[2:9],['1000','1002','droYak2','t','700','754','-'])
        self.assertFalse(self.execute('scan',row.replace(' 60 ',' 255 ').replace(' ','\t'),'dm6','droYak2'))

    def test_extended_cut(self):
        dna=''.join(random.Random(5).choices('ACGT',k=2000))
        (self.directory/'a.fa').write_text('>q\n'+dna+'\n')
        (self.directory/'b.fa').write_text('>t\n'+dna[:1000]+'G'*300+dna[1000:]+'\n')
        row='a q 950 1050 b t 950 1350 + 60\n'
        h=self.execute('extend',row,self.directory)
        r=h[0].split('\t')
        self.assertLessEqual(abs(int(r[2])-1000),4)
        self.assertEqual(int(r[7])-int(r[6]),300)

    def test_whole_contig(self):
        dna=bytes(random.Random(5).choices(b'ACGT',k=11000))
        query='>C chromosome 1\n'+'CC'+dna.decode()+'GT\n>W\n'+dna.translate(RC)[::-1].decode()+'\n'
        self.assertEqual(self.execute('alias',query)[1],'W\t11000\tC\t2\t11002\t-')
        self.assertEqual(len(self.execute('alias',query+'T')),1)

    def test_masked_alias_only_merges_ambiguities(self):
        dna=''.join(random.Random(11).choices('ACGT',k=11000))
        query='>C chromosome 1\nR'+dna+'\n>W\nY'+dna+'\n'
        self.assertEqual(len(self.execute('alias',query)),1)
        self.assertEqual(len(self.execute('alias',query,'--mask-ambiguity')),2)
        self.assertEqual(len(self.execute('alias',query.replace('Y','A'),'--mask-ambiguity')),1)


if __name__=='__main__':
    unittest.main()
