"""Root polarization, placement across ties and grouped failure controls."""
from argparse import Namespace
from collections import Counter
from itertools import combinations
from pathlib import Path
import random
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'scripts'))
import tevox_joint as joint


def resolutions(leaves):
    """Independent recursive enumeration by partitioning labelled tips."""
    if len(leaves) == 1:
        yield set()
        return
    head, *rest = sorted(leaves)
    for size in range(len(rest)):
        for side in combinations(rest, size):
            left = frozenset([head, *side])
            right = leaves-left
            for a in resolutions(left):
                for b in resolutions(right):
                    yield a | b | {s for s in (left,right) if len(s) > 1}


class Inference(unittest.TestCase):
    def test_independent_enumeration(self):
        trees = list(resolutions(frozenset(range(5))))
        self.assertEqual(len(trees),105)
        rng = random.Random(7884)
        for _ in range(25):
            counts = Counter()
            for _ in range(18):
                p = ''.join(rng.choices('0011?',k=5))
                if p.count('1')>=2 and '0' in p:
                    counts[p] += 1
            matches = [{p:{s for s in tree if all(
                c=='?' or int(c)==int(i in s) for i,c in enumerate(p))}
                for p in counts} for tree in trees]
            scores = [sum(counts[p] for p,v in match.items() if v) for match in matches]
            winners = [m for m,s in zip(matches,scores) if s==max(scores)]
            edges = {}
            for p in counts:
                if len(winners[0][p])==1 and all(m[p]==winners[0][p] for m in winners):
                    edges[p] = sum(1 << i for i in next(iter(winners[0][p])))
            votes, assignment, stats = joint.fit(5,counts)
            self.assertEqual((stats['optima'],stats['compatible']),(len(winners),max(scores)))
            self.assertEqual(assignment,edges)
            self.assertEqual(sum(votes.values()),sum(counts[p] for p in edges))

    def test_ties_and_unknowns(self):
        self.assertFalse(joint.fit(3,{'110':4,'101':4})[0])
        self.assertEqual(joint.fit(5,{})[2]['optima'],105)
        votes, placed, _ = joint.fit(4,{'1100':1,'1110':1,'11?0':12})
        self.assertEqual(sum(votes.values()),2)
        self.assertNotIn('11?0',placed)

    def test_group_quorum_conflict_and_polarity(self):
        groups = dict(x='G',y='G',z='H',w='K')
        def status(outer,mode='indel',omit=None):
            r = dict(zip('ABCDxyzw','00?1'+outer))
            return joint.polarize(r,'ABCD',groups,2,mode,omit)[:2]
        self.assertEqual(status('11??')[0],'insufficient')
        self.assertEqual(status('1101')[0],'conflict')
        self.assertEqual(status('0111')[0],'conflict')
        self.assertEqual(status('1101',omit='H'),('used','11?0'))
        self.assertEqual(status('1?11','insertion')[0],'ancestral_presence')
        self.assertEqual(status('0000')[0],'uninformative')

    def test_linkage_transitive_across_genomes_and_junctions(self):
        data = {'a':{'A':('c',0,0)},'b':{'A':('c',10,20),'X':('d',1,1)},
                'c':{'X':('d',10,15)},'d':{'X':('c',10,10)}}
        self.assertEqual(joint.linkage(data,data,10),[['a','b','c'],['d']])


class Integration(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        root = Path(temp.name)
        self.args = a = Namespace(mode='indel',min_groups=2,bootstrap=60,seed=1,
            min_support=70,block_bp=50000,output=root/'fit',matrix=root/'m',positions=root/'p',
            outgroups=root/'g',drops=None,families=None)
        a.outgroups.write_text('genome_id\tgroup_id\nx\tX\ny\tY\nz\tZ\n')
        self.loci = ['L'+str(i) for i in range(6)]
        self.matrix = ['110000']*6
        self.save()

    def save(self):
        joint.write(self.args.matrix,['locus_id',*'ABCxyz'],zip_rows(self.loci,self.matrix))
        joint.write(self.args.positions,['locus_id','genome_id','contig','start','end'],
                    ((k,g,'chr',i*60000,i*60000+12*int(c=='1'))
                      for i,(k,row) in enumerate(zip(self.loci,self.matrix))
                      for g,c in zip('ABCxyz',row) if c!='?'))

    def test_output_and_replay_guard(self):
        a = self.args
        result = joint.run(a)
        self.assertEqual((a.output/'ingroup.nwk').read_text().strip(),'((A,B)100,C);')
        self.assertEqual(result['stats']['loci'],6)
        self.assertEqual(list(joint.table(a.output/'groups.tsv'))[1][-3:],['6','6','0'])
        self.assertEqual(result['clades']['A,B']['blocks'],6)
        self.assertRaises(ValueError,joint.run,a)

    def test_direct_templates(self):
        a = self.args
        expected = joint.run(a)
        templates,calls = a.output.parent/'inner',a.output.parent/'outer'
        head = ['locus_id','genome_id','contig','start','end']
        points = list(joint.table(a.positions,head))
        joint.write(templates,head,(r for r in points if r[1].isupper()))
        joint.write(calls,head+['state','sources'],((*r,'J','A,C') for r in points if r[1].islower()))
        a.templates,a.calls,a.matrix,a.positions,a.output = [templates],calls,None,None,a.output.parent/'next'
        self.assertEqual(joint.run(a),expected)
        calls.write_text(calls.read_text().replace('A,C','C,C'))
        self.assertRaises(ValueError,joint.load,a)

    def test_deletion_restore_and_recheck(self):
        self.matrix = ['11000?']*4+['110001']*2
        self.save()
        r = joint.run(self.args)
        self.assertEqual(r['deletions']['outgroup/Z']['loci'],6)
        self.assertFalse(r['clades']['A,B']['retained'])
        self.assertEqual(r['clades']['A,B']['failed_deletions'],['outgroup/X','outgroup/Y'])

    def test_linkage_or_jackknife_can_reject(self):
        a = self.args
        a.block_bp = 60000
        a.drops = a.output.parent/'drops'
        joint.write(a.drops,['locus_id','drop_id'],((k,'arm') for k in self.loci[:4]))
        row = joint.run(a)['clades']['A,B']
        self.assertIn('few_blocks',row['failures'])
        self.assertEqual(row['failed_deletions'],['subset/arm'])

    def test_annotation_and_family_normalization(self):
        a = self.args
        a.mode = 'insertion'
        self.assertRaises(ValueError,joint.load,a)
        a.families = a.output.parent/'families'
        for last in ['unknown','T_I','U']:
            joint.write(a.families,['locus_id','family'],zip(self.loci,['R_I','r_LTR','R','T',last,last]))
            if last=='unknown':
                self.assertRaises(ValueError,joint.load,a)
                continue
            a.output = a.output.parent/last
            row = joint.run(a)['clades']['A,B']
            self.assertEqual(row['retained'],last=='U')
            self.assertEqual(len(row['families']),3 if last=='U' else 2)

    def test_bad_or_duplicate_input(self):
        a = self.args
        a.positions.write_text(a.positions.read_text().replace('60000','0').replace('60012','12'))
        self.assertRaisesRegex(ValueError,'duplicate ingroup',joint.load,a)
        self.save()
        a.positions.write_text(a.positions.read_text().splitlines()[0]+'\n')
        self.assertRaisesRegex(ValueError,'incomplete',joint.load,a)
        self.matrix[0] = '11-000'
        self.save()
        self.assertRaisesRegex(ValueError,'invalid',joint.load,a)


def zip_rows(loci,patterns):
    return ((k,*p) for k,p in zip(loci,patterns))


if __name__=='__main__':
    unittest.main()
