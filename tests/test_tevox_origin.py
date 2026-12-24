"""Polarity, splice and homologous protein-position regression checks."""
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
import sys
import unittest

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'scripts'),str(ROOT/'studies/validation/origin')]
import tevox_origin as origin
from tevox_ultrashort import FIELDS
import protein
import history


class Origin(unittest.TestCase):
    mapping = dict(a='x',b='x',c='y',d='z')
    template = dict(zip(origin.PANEL,'K LONG a,c . a,c . 0 0 SCREENED_CLEAR . DISPERSED_REVIEW'.split()))

    def assess(self, hit='HOMOLOGY_REVIEW', **kw):
        fam=dict(decision=hit,reference='Repeat',p_adjusted='.001')
        return dict(zip(origin.REPORT,origin.assess(dict(self.template,**kw),fam,self.mapping)))

    def test_counts_only_same_genome_and_distinct_groups(self):
        self.assertEqual(self.assess()['disposition'],'INSERTION_REVIEW')
        self.assertEqual(self.assess(arm_J='b,c')['joined_groups'],'y')
        self.assertEqual(self.assess(arm_J='a,b',projection_J='a,b')['geometry'],'FEW_GROUPS')
        self.assertEqual(self.assess(arm_F='d')['geometry'],'OPPOSED')
        self.assertEqual(self.assess(conflict='1')['geometry'],'OPPOSED')
        self.assertEqual(self.assess(outside_introns='a')['geometry'],'OPPOSED')
        for x in ('a,a','a,q','a,'):
            with self.assertRaises(ValueError):
                self.assess(projection_J=x)

    def test_veto_and_missingness(self):
        self.assertEqual(self.assess(history_veto='1')['disposition'],'VETO')
        self.assertEqual(self.assess('EXCLUDED')['disposition'],'VETO')
        self.assertEqual(self.assess('BACKGROUND')['disposition'],'NO_FAMILY')
        self.assertEqual(self.assess(copies='UNASSESSED')['disposition'],'CHECK_COPIES')
        self.assertEqual(self.assess(splice='UNASSESSED')['disposition'],'UNASSESSED_SPLICE')
        self.assertEqual(self.assess(target='SHORT')['disposition'],'SHORT_CONTROL')
        self.assertEqual(self.assess(splice='RNA_CDS')['disposition'],'SPLICE_AND_HOMOLOGY')
        self.assertEqual(self.assess('NO_SEED',splice='RNA_CDS',outside_introns='b,c')['disposition'],
                         'SHARED_INTRON_POSITION')
        with self.assertRaises(ValueError):
            self.assess(splice='-')

    def test_full_panel_and_replay(self):
        with TemporaryDirectory() as tmp:
            d=Path(tmp)
            origin.write(d/'groups',['genome_id','group_id'],self.mapping.items())
            origin.write(d/'panel',origin.PANEL,[list(self.template.values())])
            data='K joint 1 25 2 CLEAR T + 0 25 100 125 4000 0 0 . . 4.0 2 8191 0'.split()
            origin.write(d/'features.tsv',FIELDS,[data])
            self.assertEqual(origin.audit(d/'panel',d/'groups',d,d/'out'),1)
            for i,x in [(0,'missing'),(1,'single'),(6,'DNAREP1_DM'),(6,'TART_DV')]:
                new=data[:]
                new[i]=x
                origin.write(d/'features.tsv',FIELDS,[new])
                with self.assertRaises(ValueError):
                    origin.audit(d/'panel',d/'groups',d,d/'never')
                self.assertFalse((d/'never').exists())

    def test_no_other_gate_can_override_a_failure(self):
        for veto,splice,copies,group,hit in product(
                ('1','0'),origin.SPLICE,origin.COPY,('a,c','a'),('HOMOLOGY_REVIEW','BACKGROUND')):
            r=self.assess(hit,history_veto=veto,splice=splice,copies=copies,arm_J=group)
            self.assertEqual(r['disposition']=='INSERTION_REVIEW',
                             (veto,splice,copies,group,hit)==('0','SCREENED_CLEAR','DISPERSED_REVIEW',
                                                             'a,c','HOMOLOGY_REVIEW'))


class Transfer(unittest.TestCase):
    def test_reverse_phase(self):
        h='>lcl|C_prot_X [location=complement(join(1..60,100..162))]'
        m=protein.parse(h,40)
        self.assertEqual(protein.position(m,63),('C','-',60,99))
        self.assertEqual(protein.position(m,62),('C','-',100,100))
        self.assertEqual(protein.position(m,64),('C','-',59,59))
        self.assertIsNone(protein.parse(h,41))
        self.assertIsNone(protein.parse(h.replace('1..','<1..'),40))

    def test_disagreement(self):
        r=dict(source='yakuba',contig='X',strand='-',start='4',end='65',phase='2',nearby='.')
        t=dict(r,source='erecta')
        self.assertEqual(protein.classify([r,t,r]),'INTRON')
        self.assertEqual(protein.classify([r]),'ONE_PROBE')
        self.assertEqual(protein.classify([r,dict(t,phase='0')]),'AMBIGUOUS')
        self.assertEqual(protein.classify([r,dict(t,nearby='-2')]),'NEARBY')

    def test_conditional_costs(self):
        for tree in history.TREES.values():
            tips=list(history.leaves(tree))
            self.assertEqual(len(set(tips)),19)
            self.assertEqual(len(tips),19)
            all_one=dict.fromkeys(tips,1)
            self.assertEqual(history.compare(tree,all_one,1,1)[1],0)
            focal={x:int(x in set(history.leaves(history.CARRIERS))) for x in tips}
            self.assertEqual(history.compare(tree,focal,1,1),[1,2])
            self.assertEqual(history.costs(tree,{},1,1,{}),[0,0])


if __name__=='__main__':
    unittest.main()
