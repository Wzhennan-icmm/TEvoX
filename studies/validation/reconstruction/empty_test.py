"""Small deterministic tests for arm orientation, vetoes and group counting."""
import unittest
from empty import Arm, choose, predict, assign, reciprocal, distal
from empty_score import evaluate,reconcile


def arm(strand='+',start=0,side='L'):
    a,b=(0,4000) if (strand=='+')==(side=='L') else (4550,8550)
    return Arm('chr',strand,0,4000,a+start,b+start,3456,4100,60,4900,True)


class EmptySite(unittest.TestCase):
    def setUp(self):
        self.src={'droYak2':dict(start=100,end=200),'dm6':dict(start=300,end=300)}
        self.row={'sources':'dm6,droYak2','target':'target','strand':'+','contig':'chr','result':'PAIRED'}
        common={s+k:v for s in 'lr' for k,v in [('score',180),('margin',40),('20',15),
                                                  ('120',90),('250',156)]}
        self.rows=[dict(common,left=100,right=100,source=g,ym=90,yc=100,em=0,ec=0,known='1')
                   for g in self.src]

    def test_geometry(self):
        for strand in '+-':
            arms={('K',g,s):[arm(strand,side=s)] for s in 'LR' for g in self.src}
            result=distal(arms,'K',self.src)
            self.assertEqual(result[0],'PAIRED')
            self.assertEqual(result[4]-result[3],50)

    def test_competitor(self):
        self.assertEqual(choose([arm(),arm(start=7000)],'L'),(None,True))
        self.assertEqual(choose([arm()._replace(mapq=255)],'L'),(None,False))

    def test_reverse_return(self):
        hits={('K','target',s):[arm('-',side=s)] for s in 'LR'}
        expected={'strand':'-','contig':'chr','start':8500,'end':8550}
        # The two hits for 4 kb probes cannot both intersect disjoint
        # 4.5–7 kb return bands on this shorter interval.
        self.assertFalse(reciprocal(hits,expected,'K','target'))
        hits[('K','target','L')]=[arm('-',start=8000)]
        self.assertTrue(reciprocal(hits,expected,'K','target'))
        expected['strand']='+'
        self.assertFalse(reciprocal(hits,expected,'K','target'))

    def test_join(self):
        self.assertEqual(assign(self.row,self.rows,self.src,set(self.src))[:2],('J','SUPPORTED'))
        self.assertEqual(assign(self.row,self.rows,self.src,{'dm6'})[1],'NEEDS_RETURN')
        self.rows[0]['known']='0'
        self.assertEqual(assign(self.row,self.rows,self.src,set(self.src))[1],'UNKNOWN_BASES')

    def test_full(self):
        self.row['strand']='-'
        for r in self.rows:
            r['left'],r['right']=-200,-100
        x=assign(self.row,self.rows,self.src,set(self.src))
        self.assertEqual((x[0],x[4],x[5]),('F',100,200))
        for r in self.rows:
            r['ym']=10
        self.assertEqual(assign(self.row,self.rows,self.src,set(self.src))[1],'RESIDUE')

    def test_discrepancies(self):
        self.rows[0]['right']=109
        self.assertEqual(assign(self.row,self.rows,self.src,set(self.src))[1],'STATE_CONFLICT')
        self.rows[0]['right']=200
        self.assertEqual(assign(self.row,self.rows,self.src,set(self.src))[1],'ENDPOINT_CONFLICT')
        self.row['target']='dm6'
        with self.assertRaises(ValueError):
            assign(self.row,self.rows,self.src,set(self.src))

    def test_independence(self):
        records=[dict(target=g,group='suzukii',prior='.',decision='HIGH',state='J') for g in
                 ['suzukii','biarmipes']]
        self.assertEqual(evaluate('strict',records)[-1],'ONE')
        records.append(dict(target='droAna2',group='ananassae',prior='.',decision='CLUE',state='J'))
        self.assertEqual(evaluate('strict',records)[-1],'ONE')
        self.assertEqual(evaluate('including_review',records)[-1],'MULTIPLE')
        records.append(dict(target='elegans',group='elegans',prior='F',decision='REPLICATE',state='F'))
        self.assertEqual(evaluate('including_review',records)[-1],'OPPOSED')

    def test_previous(self):
        self.assertEqual(reconcile(dict(state='J',rank='SUPPORTED'),
                                   dict(state='.',forward='COMPETITOR'))[1],'VETO')
        a=dict(state='J',contig='a',strand='+',start=10,end=10)
        self.assertEqual(reconcile(a,a)[1],'REPLICATE')
        self.assertEqual(reconcile(a,dict(a,start=20,end=20))[1],'CONFLICT')


if __name__=='__main__':
    unittest.main()
