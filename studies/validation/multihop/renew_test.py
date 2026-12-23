"""Projection in both directions, terminal offsets and competing copies."""
import csv
import io
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest
from renew_score import judge, single
from renew_overlap import overlap


class Annotation(unittest.TestCase):
    def test_nested_and_unavailable_annotation(self):
        index = {('s', 'c'): ([(10,120,'outer'), (20,40,'nested'), (60,70,'adjacent')],
                              [10,20,60], [120,120,120])}
        self.assertEqual(list(overlap(index, 's', 'c', 30, 50)),
                         [('PARTIAL', 10, 120, 'outer', 20), ('BOTH_HALF', 20, 40, 'nested', 10)])
        self.assertEqual(list(overlap(index, 's', 'c', 50, 60)), [('PARTIAL', 10, 120, 'outer', 10)])
        self.assertEqual(next(overlap(index, 's', 'c', 120, 140))[0], 'NO_OVERLAP')
        self.assertEqual(next(overlap(index, 's', 'scaffold', 30, 50))[0], 'OFF_PANEL')


class Junctions(unittest.TestCase):
    def setUp(self):
        self.r = dict(contig='chr',strand='+',state='J',start=1000,end=1000,
                      primary=1,mapq=60,native='J',near_gap=0)

    def test_competitor_veto(self):
        other = dict(self.r,primary=0,mapq=0,start=1400,end=1400)
        self.assertEqual(single([self.r,other])[0],'COMPETITION')

    def test_two_joint_queries_required(self):
        ok = single([self.r])
        empty = single([])
        native = single([dict(self.r,native='F')])
        self.assertEqual(judge([ok,empty,native,native]),'INSUFFICIENT')
        self.assertEqual(judge([ok,ok,empty,empty]),'PAIRED')
        self.assertEqual(judge([ok,single([dict(self.r,start=1050,end=1050)]),empty,empty]),'OFFSET')
        self.assertEqual(judge([ok,ok,native,single([dict(self.r,state='F',end=1200)])]),'DISCORDANT')

    def test_residual_or_low_quality(self):
        self.assertEqual(single([dict(self.r,near_gap=16)])[0],'OTHER')
        self.assertEqual(single([dict(self.r,mapq=255)])[0],'LOW_MAPQ')


@unittest.skipUnless(shutil.which('c++'),'C++17 compiler optional')
class Chromosome(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp = tempfile.TemporaryDirectory()
        cls.base = Path(cls.temp.name)
        cls.binary = cls.base/'scan'
        subprocess.run(['c++','-std=c++17',Path(__file__).with_name('renew_scan.cpp'),
                        '-o',cls.binary],check=True)

    @classmethod
    def tearDownClass(cls):
        cls.temp.cleanup()

    def read(self,strand='+',cigar='3200=',mq=60):
        bed=self.base/'annotations'
        start,end=(1400,1500) if strand=='+' else (1900,2000)
        bed.write_text(f'yakuba y {start} {end} A\nerecta e 2300 2400 B\n')
        paf=f'y 4000 100 3300 {strand} e 5000 1000 4200 3200 3200 {mq} tp:A:P cg:Z:{cigar}'
        cmd=subprocess.run([self.binary,bed],input=paf.replace(' ','\t')+'\n',
                           capture_output=True,text=True,check=True)
        return list(csv.DictReader(io.StringIO(cmd.stdout),delimiter='\t'))

    def test_plus_minus_and_independent_annotations(self):
        for strand in '+-':
            y,e=self.read(strand)
            self.assertEqual([y['species'],e['species']],['yakuba','erecta'])
            self.assertEqual((y['x'],y['y']),(e['start'],e['end']))
            self.assertEqual((e['x'],e['y']),(y['start'],y['end']))
            self.assertEqual(e['sense'],strand)

    def test_exclusions(self):
        self.assertFalse(self.read(mq=10))
        self.assertFalse(self.read(cigar='1300=100X1800='))
        self.assertFalse(self.read(cigar='1200=100X1900='))


if __name__=='__main__':
    unittest.main()
