"""Allele-specific host-side projection checks."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import random
from illumina_score import project,rc,calls,write,read,MEASURE


class IlluminaTest(unittest.TestCase):
    def setUp(self):
        rng=random.Random(23)
        left,body,right=[''.join(rng.choices('ACGT',k=240)) for _ in range(3)]
        self.contexts={'test':{'left':left+body,'right':body+right,'short':left+right}}
        self.index={}
        for s,label,shift in [(left,'left',-240),(right,'right',0)]:
            for i in range(220):
                self.index[s[i:i+21]]=('test',label,i+shift)

    def test_all(self):
        for state,seq in self.contexts['test'].items():
            for r in (seq[190:341],rc(seq[190:341])):
                got=list(project('1',1,r,self.index,self.contexts))
                clean=[t for t in got if t[8]==0]
                self.assertTrue(clean)
                self.assertEqual({t[4] for t in clean},{state})
                self.assertTrue(all(t[5]==-50 and t[9]>=5 for t in clean))

    def test_duplicate_and_one_sided(self):
        with TemporaryDirectory() as name:
            d=Path(name)
            write(d/'counts.tsv',['run','spots','bases'],[['SRR12340897',29514572,8913400744]])
            write(d/'targets.tsv',['id'],[['test']])
            rows=[['test',i,1,'+' if i<3 else '-','short',-70,3,5,0,45,0] for i in range(1,5)]
            rows.append(['test',6,1,'+','short',-50,3,0,0,45,0])
            write(d/'measurements.tsv.gz',MEASURE,rows)
            calls(d,d)
            row,=[r for r in read(d/'junctions.tsv') if r['state']=='short']
            self.assertEqual((row['fragments'],row['starts'],row['status']),('4','1','LIMITED'))


if __name__=='__main__':
    unittest.main()
