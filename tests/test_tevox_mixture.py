"""Independent tests for linked arms, shifted deletions and sample boundaries."""
import random
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
import subprocess

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import tevox_mixture as mx
from test_tevox_reads import alignment,line


class MixtureTest(unittest.TestCase):
    def setUp(self):
        work=TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.d=Path(work.name)
        self.t=self.d/'targets'
        self.t.write_text('id\tcontig\tstart\tend\nlocus\tc\t1000\t1214\n')
        rng=random.Random(8024)
        self.seq=''.join(rng.choices('ACGT',k=8000))
        self.ref=self.d/'genome'
        self.ref.write_text('>c\n'+self.seq+'\n')
        self.sites=mx.intervals(self.t)
        self.path=self.d/'anchors'
        mx.build(self.sites,self.ref,self.path)
        self.idx=mx.anchors(self.sites,self.path)['locus']

    def test_exact(self):
        rec=alignment('q','600=214D600=')
        vals=mx.characterize(rec,1000,1214,self.idx)
        self.assertEqual(vals[-5:],[1,1,1,'OPPOSING_LENGTH','SHORT'])
        self.assertEqual(vals[:2],[27,27])

    def test_repetitive_or_ambiguous(self):
        seq=self.seq.encode()
        self.ref.write_bytes(b'>c\n'+seq+b'\n>reverse\n'+seq.translate(mx.REV)[::-1]+b'\n')
        mx.build(self.sites,self.ref,self.path)
        self.assertEqual(mx.anchors(self.sites,self.path)['locus'][3:],([],[]))
        words={0:0}
        mx.count_words(b'A'*20+b'N'+b'A'*21,words)
        self.assertEqual(words[0],1)

    def test_equivalence(self):
        self.assertEqual(mx.shifts(b'CTATGATACC',2,7),(-1,1))
        self.assertEqual(mx.shifts(b'ANNTNN',2,5),(0,0))

    def test_bad_span(self):
        rec=alignment('q','600=214D600=')
        with self.assertRaises(ValueError):mx.characterize(dict(rec,tlength='7700'),1000,1214,self.idx)
        with self.assertRaises(ValueError):mx.unpack('1-40,2-3',1,100)
        with self.assertRaises(ValueError):mx.anchors({'locus':('c',999,1214)},self.path)

    def test_offset_warning(self):
        r=alignment('q','655=214D600=')
        self.assertEqual(mx.characterize(r,1000,1214,self.idx)[-1],'SHIFTED')

    def test_transitive(self):
        rows=[dict(start=a,end=b,molecule=c) for a,b,c in
              [(1,1501,'q'),(2,1501,'q1'),(500,1602,'q1'),(520,1622,'q2'),(541,1643,'q3')]]
        self.assertEqual(sorted(map(len,mx.components(rows))),[1,4])

    def data(self):
        rows=[]
        for i in range(6):
            start=50+80*i
            left=1000-start
            rows.append(alignment('q'+str(i),str(left)+'=214D900=' if i<3 else '1800=',
                                  '-' if i%2 else '+',start))
        return rows

    def test_samples(self):
        for separate,expect in [(True,'BETWEEN_SAMPLES'),(False,'WITHIN_SAMPLE')]:
            mx.tr.write(self.d/'samples',mx.META,((f'q{i}',str(i//3 if separate else 0),i) for i in range(6)))
            mx.run(self.t,self.d/'samples',self.path,self.data(),self.d)
            self.assertEqual(next(mx.tr.table(self.d/'loci.tsv',mx.LOCUS))['status'],expect)

    def test_collision_and_orientation(self):
        meta={f'q{i}':('A',str(i)) for i in range(6)}
        for j in (1,3):
            data=dict(meta,q0=('A',str(j)))
            rows=list(mx.measure(self.sites,{'locus':self.idx},self.data(),data))
            self.assertEqual(mx.summarize(('locus','A'),rows)[-1],'REVIEW')
            self.assertIn(rows[0]['decision'],('ORIENTATION','CONFLICT'))

    def test_cli(self):
        (self.d/'reads.paf').write_text(''.join(line(r) for r in self.data()))
        cmd=[sys.executable,'-B',mx.__file__,'--targets',self.t,'--reference',self.ref,
             '--samples',self.d/'samples','--paf',self.d/'reads.paf','--output',self.d/'out']
        mx.tr.write(self.d/'samples',mx.META,[['q0','A','m0']])
        self.assertNotEqual(subprocess.run(cmd,capture_output=True).returncode,0)
        self.assertFalse((self.d/'out').exists())
        mx.tr.write(self.d/'samples',mx.META,((f'q{i}','A',i) for i in range(6)))
        subprocess.run(cmd,capture_output=True,check=True)
        self.assertEqual((self.d/'out/anchors.tsv').read_bytes(),self.path.read_bytes())
        self.assertNotEqual(subprocess.run(cmd,capture_output=True).returncode,0)


if __name__=='__main__':unittest.main()
