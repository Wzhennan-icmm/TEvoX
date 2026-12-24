import csv
import itertools
from collections import Counter
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import tevox_replicate as r


def sample():
    seq = list('ACGT'*14)
    for i in (4,9,18,27,32,45):
        seq[i] = 'ACGT'[('ACGT'.index(seq[i])+1)%4]
    return ''.join(seq)


class CopyTest(unittest.TestCase):
    def test_exact(self):
        for ref,carrier in [('ACGTAC','CCGACT'),('AACCTT','AGGATT'),('TAGTT','AAAAA'),('AAC','TTG')]:
            counts = [(ref.count(x),carrier.count(x)) for x in set(ref)&set(carrier)]
            d = r.distribution(len(ref),counts)
            truth = Counter(sum(x==y for x,y in zip(ref,p)) for p in itertools.permutations(carrier))
            self.assertEqual([truth[i] for i in range(max(truth)+1)],d)

    def test_replicates_and_ambiguity(self):
        seq = sample()
        self.assertIn(4,r.periods(seq))
        result = r.evaluate(len(seq),4,*r.measure(seq,[seq]*4))
        self.assertEqual(result[-1],'PRIORITY')
        p = 'ACGT'*14
        self.assertEqual(r.evaluate(56,4,*r.measure(p,[p]*4))[-1],'NOT_REPLICATED')
        self.assertEqual(r.evaluate(56,2,*r.measure(seq,[seq]*2))[-1],'FEW_BLOCKS')
        gapped = [seq[:20]+'-'*36]*5
        self.assertEqual(r.evaluate(56,5,*r.measure(seq,gapped))[-1],'POOR_MATCH')
        self.assertEqual(r.consensus(['AAA','ACA','ACA'],1,True),'A.A')

    def cases(self,fams):
        data = [[g,g,'.','query',sample()] for g in ['q1','q2']]
        for i,f in enumerate(fams):
            for j in range(4):
                name = 'x%d_%d'%(i,j)
                data.append([name,name,f,'copy',sample()])
        return data

    def test_block(self):
        data = self.cases(['A'])
        data.extend([['dup','x0_1','A','copy',sample()],['dup2','x0_3','B','copy',sample()]])
        q,n,f,c = r.collapse(data)
        self.assertEqual((q,n,len(f['A']),len(f['.']),c['A']),(sample(),2,3,1,4))
        for bad in (['foo','q1','A','copy',sample()],data[0],['foo','foo','A','copy',sample()[:-1]]):
            with self.assertRaises(ValueError):
                r.collapse(data+[bad])

    def test_rivals_and_panel(self):
        with TemporaryDirectory() as t:
            root = Path(t)
            for i,(family,external,expect) in enumerate([
                    (['A'],False,'SELECTION_BIAS'),(['A'],True,'COPY_REVIEW'),
                    (['A','B'],True,'COMPETING'),(['A','TART_DV'],True,'EXCLUDED'),
                    (['A','DINE-1'],True,'EXCLUDED'),(['.'],True,'UNLABELLED'),
                    ([],True,'FEW_BLOCKS')]):
                out = root/str(i)
                out.mkdir()
                r.write(root/'panel',r.INPUT,([k,*x] for k in ['one','two'] for x in self.cases(family)))
                r.prepare(root/'panel',out,external)
                self.assertIn(expect,r.replay(out))
                f = out/'features.tsv'
                lines = f.read_text().splitlines()
                f.write_text('\n'.join(lines[:-1])+'\n')
                with self.assertRaises(ValueError):
                    r.replay(out)

    def test_cli_replay(self):
        with TemporaryDirectory() as t:
            base = Path(t)
            r.write(base/'p',r.INPUT,(['k',*row] for row in self.cases(['B'])))
            cmd = [sys.executable,'-B',r.__file__]
            subprocess.run(cmd+['--panel',base/'p','--output',base/'x','--independent'],check=True)
            subprocess.run(cmd+['--replay',base/'x','--output',base/'y'],check=True)
            self.assertEqual((base/'x/summary.tsv').read_bytes(),(base/'y/summary.tsv').read_bytes())

    def test_poor_phase_metadata(self):
        for bad in ['1:2:3:2,1,1','4:9:8:12','2:0:0:1/1/1']:
            with self.assertRaises(ValueError):
                r.evaluate(36,4,36,31,bad)


if __name__=='__main__':
    unittest.main()
