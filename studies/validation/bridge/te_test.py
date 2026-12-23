"""Exercise the extra TE evidence gates with small geometric controls."""
from collections import defaultdict
import unittest

from te_anchor import counts
from te_assess import assess, outer_groups
from te_family import verdict


def source(name, **updates):
    hit = dict(locus_id='T',source=name,target='X',status='PASS',mode='join',strand='+',
               contig='chr',start=101,end=101)
    hit.update(updates)
    return hit


class TestBridgeTE(unittest.TestCase):
    def setUp(self):
        self.regions = defaultdict(list)
        self.orient = {('T','a','b'):'+',('T','a','c'):'-',('T','b','c'):'-'}
        self.pair = [source('a'),source('b')]
        self.intermediate = source('c',strand='-')

    def score(self,sources,need=2,known=None):
        return assess(sources,self.orient,self.regions,{'a','b'},{'a'},need,known)

    def test_intermediate_needs_a_carrier(self):
        self.assertEqual(self.score([self.intermediate]),'NO_CARRIER')
        self.assertEqual(self.score(self.pair),'NO_BRIDGE')
        self.assertEqual(self.score(self.pair+[self.intermediate]),'JOIN')
        self.assertEqual(self.score([self.pair[1],self.intermediate],1),'NO_ANNOTATED_CARRIER')
        self.assertEqual(self.score([self.pair[0],self.intermediate]),'ONLY_ONE_CARRIER')
        self.assertEqual(self.score([self.pair[0],self.intermediate],1),'JOIN')

    def test_ambiguous_and_displaced(self):
        for status in ['BOTH_FORMS','COMPETITOR','DISTAL_CONFLICT']:
            self.assertEqual(self.score(self.pair+[source('c',status=status)]),'VETO_COMPETITOR_OR_CONFLICT')
        for kw in [dict(contig='other'),dict(strand='+'),dict(mode='full'),dict(end=127)]:
            self.assertEqual(self.score(self.pair+[dict(self.intermediate,**kw)]),'SOURCE_CONFLICT')
        self.assertEqual(self.score(self.pair+[dict(self.intermediate,status='DISTAL_MISSING')]),'NO_BRIDGE')

    def test_annotation_and_previous_state(self):
        self.assertEqual(self.score(self.pair+[self.intermediate],known=('chr',50,50)),'HISTORICAL_CONFLICT')
        self.regions['X','chr'].append((101,105))
        self.assertEqual(self.score(self.pair+[self.intermediate]),'ANNOTATION_CONFLICT')

    def test_counts_only_independent_outer_groups(self):
        calls={g:dict(status='JOIN') for g in ['biarmipes','suzukii','dm6','orena','droAna2']}
        self.assertEqual(outer_groups(calls,'JOIN'),{'suzukii','droAna2'})

    def test_family_guards(self):
        row=dict(family='A',pattern='??+??+',shared_refs=1,excluded_match=0,droYak2_diverse=1,droEre1_diverse=1)
        self.assertEqual(verdict(row),'TWO_LABELS')
        self.assertEqual(verdict(dict(row,pattern='??1??+')),'ONE_LABEL')
        for fam in ['DNAREP1_DM','tart_DV','DINE-1']:
            self.assertEqual(verdict(dict(row,family=fam)),'EXCLUDED_NAME')
        self.assertEqual(verdict(dict(row,shared_refs=0)),'NO_SHARED_REFERENCE')
        self.assertEqual(verdict(dict(row,excluded_match=1)),'EXCLUDED_SEQUENCE')

    def test_aligned_bases_outside_body(self):
        p=['c','4800','0','4000','+','e','6000','200','4200','4000','4000','60','cg:Z:4000=']
        self.assertEqual(counts(p,(1500,1700),(1700,1900)),[700,100,100,700])
        p[2:5]=['500','4500','-']
        self.assertEqual(counts(p,(2800,3000),(1700,1900)),[700,100,100,700])
        p[-1]='cg:Z:1400=100X2500='
        self.assertEqual(counts(p,(2800,3000),(1700,1900)),[700,0,100,700])
        self.assertIsNone(counts(p,(3400,3800),(1700,1900)))


if __name__=='__main__':
    unittest.main()
