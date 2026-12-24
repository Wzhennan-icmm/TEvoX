"""Whole-reference, strand, transitive and exclusion checks without external tools."""
from itertools import combinations
from pathlib import Path
import random
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
sys.path.insert(0,str(ROOT/'studies/validation/rediscovery'))
import tevox_families as f
from family_audit import fragment_contacts


def ref(n=100,cl='LTR/Gypsy',seed='.',h=5):
    return f.Ref('D',cl,'.',seed,n,n,h,'0'*64)


def hsp(a,b,z='+',p=100,i=10000,c=10000):
    return {(x,z):(p,i,c) for x in (a,b)}


def links(refs,pairs):
    return {(a,b):f.classify(refs,a,b,h) for (a,b),h in pairs.items()}


class Families(unittest.TestCase):
    def setUp(self):
        self.tmp=TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.d=Path(self.tmp.name)

    def test_mutual_and_ambiguous_strands(self):
        r={'A':ref(),'B':ref()}
        both=hsp('A','B','-')
        self.assertEqual(f.classify(r,'A','B',both)[:2],('DIRECT','-'))
        both.update(hsp('A','B','+'))
        self.assertEqual(f.classify(r,'A','B',both)[0],'AMBIGUOUS')
        self.assertEqual(f.classify(r,'A','B',{('A','+'):both['A','+']})[0],'ASYMMETRIC')
        self.assertEqual(f.classify(r,'A','B',hsp('A','B',p=80,i=8000,c=8000))[0],'DIRECT')

    def test_category_and_complexity(self):
        pair=hsp('A','B')
        for b,status in [(ref(cl='DNA/P'),'CLASS_CONFLICT'),(ref(cl='Unknown'),'DIRECT'),
                         (ref(h=3.4999),'SIMPLE'),(ref(cl='LTR/Copia'),'CLASS_CONFLICT')]:
            self.assertEqual(f.classify({'A':ref(),'B':b},'A','B',pair)[0],status)
        self.assertTrue(f.compatible('LTR/Pao','LTR/Bel-Pao'))
        self.assertTrue(f.compatible('DNA/TcMar-Tc1','DNA/Tc1-Mariner'))
        self.assertFalse(f.compatible('DNA/TcMar-Tc1','DNA/TcMar-Mariner'))
        self.assertFalse(f.compatible('DNA/CMC-Transib','LTR/Gypsy'))

    def test_hsp_filter_on_both_lengths(self):
        refs={'A':ref(100),'B':ref(160)}
        lines=['A A 100 100 1 100 1 100 100 100 0 60 0',
               'A B 100 160 1 90 2 91 79 100 20 55 1e-10',
               'A B 100 160 1 90 2 91 80 100 20 56 1e-10',
               'A B 100 160 1 79 3 81 79 79 0 100 1e-30']
        self.assertEqual(f.reduce_hits(lines,refs),[('A','B','+',80,100,20)])
        self.assertEqual(f.classify(refs,'A','B',hsp('A','B',p=80,i=8000,c=5000))[0],'CONTAINED')

    def test_chain_and_relative_orientation(self):
        refs={x:ref() for x in 'ABC'}
        pairs={('A','B'):hsp('A','B','-'),('B','C'):hsp('B','C','-')}
        for cross in (None,'-','+'):
            if cross:
                pairs['A','C']=hsp('A','C',cross)
            group=f.cluster(refs,links(refs,pairs))
            self.assertEqual(group,f.cluster(dict(reversed(list(refs.items()))),
                                            links(refs,dict(reversed(list(pairs.items()))))))
            if cross=='+':
                self.assertEqual(group,{'A':('A','+',3),'B':('A','-',3),'C':('A','+',3)})
            else:
                self.assertEqual(len({g[0] for g in group.values()}),2)
                self.assertNotEqual(group['A'][0],group['C'][0])

    def test_names_and_reverse_exact_alias(self):
        # A 50 bp fragment cannot pass 80/80/80, but an exact reverse alias
        # must never escape the original name veto.
        s=''.join(random.Random(9).choices('ACGT',k=50))
        t=s.translate(str.maketrans('ACGT','TGCA'))[::-1]
        p=self.d/'lib.fa'
        p.write_text('>FB\n'+s.lower()+'\n>other\n'+t+'\n')
        g=self.d/'ref.gff'
        g.write_text('FB\t.\tLINE\t1\t50\t.\t+\t.\tID=FB;name=Dmel\\TART_DV;type=LINE;subtype=I\n')
        e=self.d/'exclude'
        e.write_text('')
        refs=f.metadata(p,e,g)
        self.assertEqual(refs['FB'].species,'Dmel')
        self.assertEqual(refs['FB'].seed,'NAME')
        self.assertEqual(refs['other'].seed,'IDENTICAL')
        e.write_text('not-in-library\n')
        with self.assertRaises(ValueError):
            f.metadata(p,e,g)

    def test_veto_without_a_bridge(self):
        r={'A':ref(seed='LIST'),'B':ref(cl='DNA/P'),'C':ref(n=200),'D':ref(n=200),'E':ref()}
        pairs={('A','B'):hsp('A','B'),('B','C'):hsp('B','C',c=5000),
               ('C','D'):hsp('C','D',p=200),('D','E'):hsp('D','E',c=5000)}
        edges=links(r,pairs)
        groups=f.cluster(r,edges)
        self.assertNotEqual(groups['A'][0],groups['B'][0])
        self.assertEqual(f.quarantine(r,edges,groups),
                         {'A':'LIST','B':'ALIAS','C':'FRAGMENT','D':'FAMILY'})

    def test_private_fragment_does_not_vote(self):
        refs={'A':ref(n=200),'B':ref(n=600),'C':ref(n=600)}
        pairs={('A','B'):hsp('A','B','-',p=192,i=9600,c=3200)}
        for expected in ('UNIQUE_CONTACT','MULTIPLE'):
            groups=f.cluster(refs,links(refs,pairs))
            self.assertEqual(len({g[0] for g in groups.values()}),3)
            self.assertEqual(fragment_contacts(refs,pairs,groups,{})[0][2],expected)
            pairs['A','C']=hsp('A','C',p=192,i=9500,c=3200)

    def test_replay(self):
        path=self.d/'alignments.tsv'
        f.write(self.d/'references.tsv',f.REFS,[(k,*ref()) for k in 'AB'])
        hits=[(u,v,'-',90,100,0) for u,v in ('AB','BA')]
        f.write(path,f.HITS,hits)
        self.assertEqual(f.report(self.d),(2,1,0))
        self.assertEqual(list(f.table(self.d/'members.tsv',f.MEMBERS))[1][6],'-')
        for bad in (hits+[hits[0]],[('A','B','+',98,100,11)],[('A','A','+',90,100,0)]):
            f.write(path,f.HITS,bad)
            with self.assertRaises(ValueError):
                f.report(self.d)

    def test_random_signed_partition_is_complete(self):
        rng=random.Random(95153)
        refs={k:ref() for k in 'ABCDEFGHIJK'}
        for _ in range(30):
            pairs={(a,b):hsp(a,b,rng.choice('+-')) for a,b in combinations(refs,2) if rng.random()<.65}
            edges=links(refs,pairs)
            clusters=f.cluster(refs,edges)
            for a,b in combinations(refs,2):
                if clusters[a][0]==clusters[b][0]:
                    self.assertEqual(edges[a,b][1],'-' if clusters[a][1]!=clusters[b][1] else '+')


if __name__=='__main__':
    unittest.main()
