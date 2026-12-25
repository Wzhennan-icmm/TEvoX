"""Unit tests for copy topology, masked flanks and nested boundaries."""
import unittest
from pao_ltr import ends,length,distance
from pao_hosts import linked
from pao_quartet import votes,wins
from pao_tree import nj,partitions,forced_losses
from pao_spacing import probe
from pao_context import symbols


class TestPao(unittest.TestCase):
    def test_polarity(self):
        tree=nj('ABCD',[1,6,6,6,6,1])
        edges=list(partitions(tree))
        self.assertEqual([k for x,y,k,n in edges if n==2],['A,B|C,D'])
        self.assertEqual(sorted(forced_losses(tree,x,y,'A') for x,y,_,_ in edges),[1,2,2,3,3])

    def test_symbols(self):
        rows=symbols('ABC',{'A':{0:'A',1:'G'},'B':{0:'T',1:'A'},'C':{0:'A'}})
        self.assertEqual(next(rows),[0,'0','1','0'])
        self.assertEqual(next(rows),[1,'0','1','.'])

    def test_votes(self):
        self.assertEqual(votes('ABCD',dict(zip('ABCD','0110'))),'D')
        self.assertIsNone(votes('ABCD',dict(zip('ABCD','0122'))))
        self.assertIsNone(votes('ABCD',dict(zip('ABCD','010.'))))
        self.assertEqual(wins({'A':4,'B':4}),'.')

    def test_outer(self):
        x=dict(subject='X_LTR#LTR/Pao',length='294',matches='292',sstart='294',send='1')
        left=dict(x,query='xL',qstart='4707',qend='5000')
        right=dict(x,query='xR',qstart='1',qend='292')
        self.assertEqual(ends([left,right]),(294,292,1))
        self.assertEqual(ends([left,dict(right,sstart='1',send='294')]),(0,0,0))
        self.assertEqual(ends([left,dict(right,qstart='3')]),(0,0,0))

    def test_ambiguity(self):
        self.assertEqual(length('TTGTCCGTAA',4,6),2)
        self.assertEqual(length('CTGNNN',3,4),0)
        self.assertEqual(distance('AGCT','ACGT'),2)
        self.assertEqual(distance('AC','ACT'),1)

    def test_interbase_spacing(self):
        self.assertEqual(probe({673:(-1201,True),676:(-1198,True)},0),2)
        self.assertEqual(probe({673:(0,True),676:(217,True)},0),216)
        self.assertIsNone(probe({673:(-20,True)},0))

    def test_mapping(self):
        l=dict(tstart='7100',tend='7400',strand='-',contig='c')
        r=dict(tstart='10',tend='310',strand='-',contig='c')
        c=dict(contig='c',tstart='325',tend='7095',query='short')
        self.assertEqual(linked([l],[r],[c])[0],'SHORT')
        self.assertEqual(linked([l],[r],[c,c])[0],'UNRESOLVED')
        self.assertEqual(linked([l],[r,dict(r)],[c])[0],'NO_PAIR')
        self.assertEqual(linked([l],[dict(r,strand='+')],[c])[0],'DISCORDANT')


if __name__=='__main__':
    unittest.main()
