"""Boundary, grouping and full-query host guard tests."""
import os
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory
import unittest
from copies_measure import rc
from copies_reduce import graph,index,metadata,words


def entry(tag,c,a,role='copy',left=(),right=()):
    return ['Q',tag,'target',c,a,a+32,'+',role,32,set(left),set(right)]


class Edges(unittest.TestCase):
    def test_distinct(self):
        a=entry('a','A',0,'carrier',['L'],['R'])
        b=entry('b','B',10,'carrier')
        c=entry('c','C',10,left=['L'],right=['R'])
        d=entry('d','C',50042,left=['L'])
        e=entry('e','C',50043)
        self.assertEqual(set(graph([e,b,c,d,a])),
                         {('Q','a','c','both'),('Q','d','e','near'),('Q','b','a','carriers')})

    def test_missing_carrier(self):
        with self.assertRaises(ValueError):
            list(graph([entry('a','A',5,'carrier')]))

    def test_word_risk(self):
        self.assertFalse(words('A'*12+'CGT'))
        self.assertFalse(words('A'*8+'C'*7))
        self.assertTrue(words('ACGT'*4))

    def test_annotation(self):
        bed=index([('X',10,110,'DNAREP1_DM'),('X',53,65,'ordinary')])
        genes=index([('X',65,73,'exon')])
        self.assertEqual(metadata('A','X',53,65,bed,genes),('PARTIAL',0,1,1))
        self.assertEqual(metadata('A','X',65,66,bed,genes),('PARTIAL',1,1,1))
        self.assertEqual(metadata('A','Y',10,30,bed,genes),('.',0,0,0))
        label=index([('Y',10,50,'full')])
        self.assertEqual(metadata('A','Y',10,42,label,genes)[0],'full')
        self.assertEqual(metadata('A','Y',10,41,label,genes)[0],'PARTIAL')


@unittest.skipUnless(shutil.which(os.environ.get('CXX','c++')),'C++17 unavailable')
class Scanner(unittest.TestCase):
    def test_strands_and_full_span(self):
        seq='AACGTCAGTCGACTGCATGCGTATTGCATC'
        with TemporaryDirectory() as temp:
            p=Path(temp)
            src=Path(__file__).with_name('copies_scan.cpp')
            subprocess.run([os.environ.get('CXX','c++'),'-std=c++17',src,'-o',p/'test'],check=True)
            (p/'probe').write_text('q '+seq+'\n')
            def scan(s,mode):
                (p/'genome').write_text('>c\n'+s+'\n')
                lines=subprocess.check_output([p/'test',p/'probe',p/'genome',mode],text=True)
                return lines.splitlines()
            self.assertEqual(scan('A'*120+rc(seq)+'A'*120,'scan')[-1],
                             'H\tq\tc\t120\t150\t-\t30')
            self.assertEqual(scan(seq,'scan'),['X\tq\t0'])
            self.assertEqual(scan(seq,'first')[-1],'H\tq\tc\t0\t30\t+\t30')
            self.assertEqual(scan('N'*6+seq[6:],'first')[-1],'H\tq\tc\t0\t30\t+\t24')
            self.assertEqual(scan('N'*7+seq[7:],'first'),['X\tq\t0'])
            self.assertEqual(scan('N'*6+seq[6:],'exact'),['X\tq\t0'])


if __name__=='__main__':
    unittest.main()
