"""Small fixtures exercising the independent relative and host checks."""
import unittest
from collections import Counter
from random import Random
from pathlib import Path
from tempfile import TemporaryDirectory

from prospect_map import resolve,anchor_data
from prospect_repeat import compare
from prospect_holdout import similarity,shuffled
from prospect_score import status,holdout


def hit(mode='F',left=120,right=150,identity=.9,strand='-',native='F'):
    return ['G','a',mode,'b','chr',strand,60,1,left,right,80,80,identity,1,30,30,native]


class TestProspect(unittest.TestCase):
    def test_reverse_anchor(self):
        p='q 2430 0 2430 - chr 30000 100 2500 2400 2430 60 cg:Z:1200=30I1200='.split()
        self.assertEqual(anchor_data(p,30),[1300,1300,80,80,1,1])
        with self.assertRaises(ValueError):
            anchor_data(p,31)

    def test_dual_placement(self):
        self.assertEqual(resolve([hit(),hit('J')])[0],'PLACED')
        self.assertEqual(resolve([hit(),hit('J',identity=.779)])[0],'WEAK')
        self.assertEqual(resolve([hit(),hit('J'),hit()])[0],'PARTIAL_OR_MULTI')
        self.assertEqual(resolve([hit(),hit('J',left=113)])[0],'DISCORDANT')
        self.assertEqual(resolve([hit(),hit('J',strand='+')])[0],'DISCORDANT')
        self.assertIsNone(resolve([hit('J')])[1])
        self.assertEqual(resolve([hit('J')],zero=True)[0],'PLACED')

    def test_context(self):
        origin=dict(contig='chr',strand='-',start=120,end=150)
        self.assertEqual(status(origin,hit(),hit(),hit()),'LONG_CONTEXT')
        self.assertEqual(status(origin,hit(),hit(strand='+'),hit()),'RETURN_MISMATCH')
        self.assertEqual(status(origin,hit(),hit(),hit(left=138)),'CROSS_CONFLICT')
        short=hit(right=120,native='J')
        self.assertEqual(status(origin,short,hit('J'),short),'SHORT_CONTEXT')
        self.assertEqual(status(origin,short,None,short),'NO_RETURN')
        self.assertEqual(status(origin,short,hit('J'),None),'VARIABLE_CONTEXT')
        self.assertEqual(status(origin,None,None,short),'UNPLACED')

    def test_shift_scoring(self):
        best=compare('ACG'*10,'GAC'*8)
        self.assertEqual(best('ACG'*10,15),(3,0,30,24))
        self.assertEqual(similarity('TAGCTA','AGCT'),6)
        self.assertLess(best('T'*40,20)[2],30)
        with self.assertRaises(ValueError):
            best('N'*40,20)

    def test_transition_counts(self):
        s='GGACGTTGTTGACAAAGC'
        rng=Random(1)
        draws={shuffled(s,rng) for _ in range(50)}
        self.assertGreater(len(draws),10)
        for t in draws:
            self.assertEqual(t[0]+t[-1],s[0]+s[-1])
            self.assertEqual(Counter(zip(s,s[1:])),Counter(zip(t,t[1:])))


    def test_holdout_counts(self):
        with TemporaryDirectory() as tmp:
            folder=Path(tmp)
            (folder/'windows.tsv').write_text(
                'locus_id\thosts\tsame_unit\tmode_bp\nA\t4\t4\t6\n')
            (folder/'relatives.tsv').write_text(
                'locus_id\trelative\tdiagnosis\tspan\n'
                'A\tsantomea\tLONG_CONTEXT\t12\n'
                'A\torena\tNO_RETURN\t.\n'
                'A\tteissieri\tUNPLACED\t.\n')
            source=folder/'shuffle.tsv'
            source.write_text('locus_id\trelative\tspan\tperiod\tobserved\tscore\tcount\n'
                              'A\tsantomea\t12\t6\t11\t10\t1998\n'
                              'A\tsantomea\t12\t6\t11\t11\t1\n')
            holdout(folder,folder)
            self.assertIn('0.0010\t0.0030',(folder/'holdout.tsv').read_text())
            source.write_text(source.read_text().replace('1998','1997'))
            with self.assertRaises(ValueError):
                holdout(folder,folder)


if __name__=='__main__':
    unittest.main()
