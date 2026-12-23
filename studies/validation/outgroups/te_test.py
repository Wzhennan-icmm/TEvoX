"""Small controls for the separate TE-only projection assay."""
import unittest

from te_panel import coordinates
from te_score import compatible, paf_hit, primary, reconcile, reverse


def paf(cigar='800=', strand='+', mode='join', qlen=800, end=900, mq=60):
    return ['te.src.'+mode,str(qlen),'0',str(qlen),strand,'chr','10000','100',str(end),
            str(qlen),str(qlen),str(mq),'tp:A:P','nn:i:0','cg:Z:'+cigar]


def source(g, **kwargs):
    row = dict(locus_id='locus',genome_id='outgroup',source=g,mode='join',contig='chr',
               strand='+',start=500,end=500,annotated=1,status='PASS',families='fam')
    return dict(row,**kwargs)


class OutgroupTests(unittest.TestCase):
    def setUp(self):
        self.flanks = dict(a=b'A'*800,b=b'A'*800,c=b'T'*800)

    def test_coordinates(self):
        row = dict(positions='s/c:1-40,t/q:10-10', s='1', t='0')
        self.assertEqual(coordinates(row), {'s':('c',1,40), 't':('q',10,10)})
        for extra in ['t/q:10-10','s/c:3-1']:
            with self.assertRaises(ValueError):
                coordinates(dict(row,positions=row['positions']+','+extra))

    def test_reverse_and_interrupted_edges(self):
        cut = paf_hit(paf('400=4D400=',strand='-',end=904))
        self.assertEqual((cut['strand'],cut['start'],cut['end']), ('-',502,502))
        self.assertIsNone(paf_hit(paf('400=7D400=',end=907)))
        self.assertIsNone(paf_hit(paf('340=25X435=')))
        with self.assertRaises(ValueError):
            paf_hit(paf('800M'))
        with self.assertRaises(ValueError):
            paf_hit(paf('810='))

    def test_homologous_body(self):
        def event(cigar, end=980):
            return paf_hit(paf(cigar,mode='full',qlen=880,end=end))
        self.assertEqual(event('880=')['body_paired'],80)
        self.assertIsNone(event('400=40X440='))
        self.assertIsNone(event('430=20I430=',960))

    def test_competing_crossings(self):
        hit = paf_hit(paf())
        self.assertEqual(primary([dict(hit,mapq=255)])[0],'NO_PRIMARY')
        self.assertEqual(primary([hit,dict(hit,mode='full')])[0],'BOTH_FORMS')
        second = dict(hit,primary=False,matched=720,start=1000)
        self.assertEqual(primary([hit,second])[0],'COMPETITOR')
        self.assertEqual(primary([hit,dict(second,matched=719)])[0],'join')

    def test_two_distinct_templates(self):
        pair = [source('a'),source('b',annotated=0)]
        self.assertEqual(reconcile(pair,self.flanks,{})[1]['strong'],0)
        self.assertIsNone(reconcile([source('a')]*2,self.flanks,{})[1])
        self.assertIsNone(reconcile([dict(r,annotated=0) for r in pair],self.flanks,{})[1])
        self.assertTrue(compatible(source('a'),source('c',strand='-'),self.flanks))
        self.assertFalse(compatible(source('a'),source('c'),self.flanks))
        self.assertEqual(reverse(b'GATTACA'),b'TGTAATC')

    def test_missing_and_conflict(self):
        pair = [source('a'),source('b')]
        for third in [source('c',status='DISTAL_CONFLICT'),source('c',status='BOTH_FORMS'),
                      source('c',strand='-',start=526),source('c',strand='-',mode='full')]:
            self.assertIsNone(reconcile(pair+[third],self.flanks,{})[1])
        self.assertIsNone(reconcile(pair[:1]+[source('b',status='DISTAL_MISSING')],self.flanks,{})[1])
        self.assertEqual(reconcile(pair,self.flanks,{},('chr',800,803))[0],'HISTORICAL_CONFLICT')
        self.assertEqual(reconcile(pair,self.flanks,{'chr':[(499,501,'fam')]})[0],'ANNOTATION_CONFLICT')


if __name__ == '__main__':
    unittest.main()
