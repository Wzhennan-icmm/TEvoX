"""Exercise the graph itself, raw transfer, geometry, abstention and replay."""
import csv
from pathlib import Path
import random
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import tevox_graph as g


def dna(seed,n):
    return ''.join(random.Random(seed).choices('ACGT',k=n))


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))


def case(sample='A',group='a',strand='+',label='one'):
    s = dna(11,300)
    t = dna(1,75)+s[10:240]+dna(3,33)
    w = [[label,sample,group,'external','ctg',200,strand,110,'OPEN',t]]
    cut = 215
    a = []
    for arm,u,v in [('left',-83,-35),('right',33,74),('outer',80,114)]:
        x,y = cut+u,cut+v
        if strand=='-':
            x,y = len(t)-y,len(t)-x
        a.append([label,sample,arm,'ctg',200+x,200+y,strand,'RETURN'])
    return w,a


def donors():
    return [['one','d1','g1','pivot','c',50,'+',150,'OPEN',dna(11,300)],
            ['one','d2','g2','near','c',80,'+',150,'OPEN',dna(11,300)]]


class Graph(unittest.TestCase):
    def test_all_offsets_against_scalar_oracle(self):
        seqs = {str(i):dna(i,128) for i in range(8)}
        seqs['dup'] = seqs['1']
        graph = g.Graph(seqs)
        target = dna(222,78)+'N'+seqs['2']+'A'
        scores = graph.align(target)
        for key,(total,left,right) in scores.items():
            for offset,val in enumerate(total):
                score = [0,0]
                for i,b in enumerate(seqs[key]):
                    if target[i+offset]==b:
                        x = i-64 if i>=64 else 63-i
                        score[int(i>=64)]+=4 if x<12 else 2 if x<36 else 1
                self.assertEqual((sum(score),*score),(val,left[offset],right[offset]))
        self.assertEqual(scores['2'][0][79],248)
        self.assertEqual(scores['1'],scores['dup'])
        self.assertLess(graph.counts()[1],len(seqs)*g.W)

    def test_arm_tie_symmetry(self):
        # The joint optimum is at offset 65. A second arm-only peak
        # five bases away must veto transfer on either orientation.
        values = bytes((2,8,2,1,1,1,8,1,1))
        for arm,center in [(values,65),(values[::-1],71)]:
            pos,score = g.arm_peak({'x':(arm,)},['x'],0,center,False)
            self.assertEqual(score,8)
            self.assertGreater(abs(pos-center),3)
        self.assertEqual(g.arm_peak({'x':(values,)},['x'],0,65,True),(65,8))

    def test_shared_node_does_not_enable_mosaic(self):
        s = dna(10,128)
        a,b = s[:66]+dna(13,62),dna(15,62)+s[62:]
        graph = g.Graph({'a':a,'b':b})
        totals = graph.align(s)
        self.assertEqual(totals['a'][1][0],124)
        self.assertEqual(totals['b'][2][0],124)
        self.assertLess(max(x[0][0] for x in totals.values()),248)

    def setUp(self):
        self.temp = TemporaryDirectory()
        self.d = Path(self.temp.name)
        self.out = self.d/'output'

    def tearDown(self):
        self.temp.cleanup()

    def call(self,w,a):
        g.write(self.d/'w',g.WINDOWS,w)
        g.write(self.d/'a',g.ANCHORS,a)
        g.run(self.d/'w',self.d/'a',self.out)
        return [r for r in table(self.out/'sample.tsv') if r['mode']=='graph']

    def test_coordinate_and_replay(self):
        x,a = case()
        y,b = case('B','b','-')
        result = self.call(donors()+x+y,a+b)
        self.assertEqual([r['offset'] for r in result],['215','215'])
        self.assertEqual([int(r['cut']) for r in result],[415,200+len(y[0][-1])-215])
        self.assertEqual(table(self.out/'summary.tsv')[-1]['decision'],'MULTI_GROUP_REVIEW')
        self.assertTrue((self.out/'variation.gfa').read_text().startswith('H\tVN:Z:1.0'))
        self.assertIn('\nP\t',(self.out/'variation.gfa').read_text())
        replay = self.d/'replay'
        subprocess.run([sys.executable,'-B',g.__file__,'--replay',self.out,
                        '--output',replay],check=True,stdout=subprocess.DEVNULL)
        for f in self.out.glob('*.tsv'):
            self.assertEqual((replay/f.name).read_bytes(),f.read_bytes())
        self.assertFalse((replay/'variation.gfa').exists())

    def test_one_group(self):
        x,a = case()
        y,b = case('B')
        self.call(donors()+x+y,a+b)
        self.assertEqual(table(self.out/'summary.tsv')[-1]['decision'],'ONE_GROUP')

    def test_gaps_duplicates_and_strand(self):
        w = donors()
        for name in ('gap','duplicate','inverted'):
            row = case(name)[0][0]
            s = row[-1]
            row[-1] = {'gap':s[:214]+'N'+s[215:],'duplicate':s+s,
                       'inverted':s.translate(g.COMP)[::-1]}[name]
            w.append(row)
        r = self.call(w,[])
        self.assertEqual([x['reason'] for x in r],['GAP','AMBIGUOUS','STRAND'])

    def test_two_groups_needed_even_with_donors(self):
        w,a = case()
        d = donors()
        d[1][2] = 'g1'
        self.assertEqual(self.call(d+w,a)[0]['reason'],'ONE_DONOR_GROUP')

    def test_unresolved_anchors(self):
        w,anchors = donors(),[]
        for name in ('context','missing','extra','reverse','split','nonreturn'):
            x,a = case(name)
            if name=='context':
                x[0][8] = 'FAIL'
            if name=='missing':
                a.pop()
            if name=='extra':
                a.append(a[0][:])
            if name=='reverse':
                a[0][6] = '-'
            if name=='split':
                a[2][3] = 'other'
            if name=='nonreturn':
                a[1][7] = 'MAP'
            w+=x
            anchors+=a
        r = self.call(w,anchors)
        self.assertEqual([x['local'] for x in r],['PASS']*6)
        self.assertEqual([x['decision'] for x in r],['CONTEXT_FAIL']+['ANCHOR_FAIL']*5)

    def test_no_usable_donor_and_masked(self):
        w,a = case()
        d = donors()
        d[0][8] = 'FAIL'
        d[1][3] = 'masked'
        self.assertEqual(self.call(d+w,a)[0]['reason'],'NO_DONOR')

    def test_malformed_inputs(self):
        w,a = case()
        for key,value in [(2,'g1'),(5,-1),(7,999),(8,'ok'),(9,'X'*300)]:
            row = w[0][:]
            row[key] = value
            with self.assertRaises(ValueError):
                self.call(donors()+[row],a)
        self.assertFalse(self.out.exists())

    def test_bad_replay(self):
        w,a = case()
        self.call(donors()+w,a)
        path = self.out/'features.tsv'
        lines = path.read_text().splitlines()
        path.write_text('\n'.join(lines[:-1])+'\n')
        with self.assertRaises(ValueError):
            g.run(None,None,self.d/'bad',self.out)
        self.assertFalse((self.d/'bad').exists())


if __name__=='__main__':
    unittest.main()
