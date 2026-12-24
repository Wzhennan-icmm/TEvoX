import unittest
from tempfile import TemporaryDirectory
from pathlib import Path
from transcripts import FIELDS,intervals,annotate,pieces,read,write
from transcripts_controls import project
from transcripts_rbh import LINKS,RBH,cautions,score


def model(strand='+'):
    return ['yakuba','tx','g','chr',strand,
            '100-150,180-230' if strand=='+' else '180-230,100-150',
            '120-150,180-205','host protein']


def hit(cigar='100=',strand='+',length=100):
    return ['A',12,12+length,strand,'yakuba','tx',0,100,cigar]


class Edges(unittest.TestCase):
    def test_direction(self):
        for z in ('+','-'):
            coding,sites=intervals(model(z))
            self.assertEqual(sites,[50,100])
            self.assertEqual(coding.count(1),55)
            self.assertEqual(coding.index(1),20 if z=='+' else 25)
            for orientation in ('+','-'):
                row,audit=next(annotate(hit(strand=orientation),model(z)))
                self.assertEqual(row[1:4],[12,112,orientation])
                self.assertEqual(row[8:12],[100,55,2,1])
                self.assertEqual(audit[-1],'50')

    def test_gapped_junction(self):
        row,_=next(annotate(hit('50=1D50=',length=101),model()))
        self.assertEqual(row[11],0)
        row,_=next(annotate(hit('45=4X51='),model()))
        self.assertEqual(row[11],0)
        row,_=next(annotate(hit('46=2X52='),model()))
        self.assertEqual(row[11],1)

    def test_nonbridging(self):
        self.assertEqual(list(annotate(hit('50=12D50=',length=112),model())),[])
        row,_=next(annotate(hit('64=12D36=',length=112),model()))
        self.assertEqual(row[1:3],[12,76])
        self.assertEqual(row[11],1)
        row,_=next(annotate(hit('20=12I68=',length=88),model()))
        self.assertEqual(row[1:3],[32,100])
        self.assertEqual(row[11],1)

    def test_malformed(self):
        for c in ('100M','10=','88=1I12=','90=10D','99=1D1X','100=0X'):
            with self.assertRaises(ValueError):
                list(pieces(hit(c)))

    def test_marginal_exon(self):
        h=['B',0,60,'+','yakuba','tx',0,60,'60=']
        row,_=next(annotate(h,model()))
        self.assertEqual(row[10:12],[1,0])

    def test_short_gap(self):
        m=model()
        m[5]='100-150,152-202'
        row,_=next(annotate(hit(),m))
        self.assertEqual(row[10:12],[2,0])

    def test_projection(self):
        row=['event','yakuba','g','tx','A','chr',100,150,120,140]
        for sign in ['+','-']:
            runs=next(pieces(hit(strand=sign)))
            self.assertEqual(project(model(sign),runs,row,[50]),
                             (50,50,'12-62',20,20,'32-52','62'))
        runs=next(pieces(hit(strand='-')))
        self.assertEqual(project(model(),runs,row,[50]),
                         (50,50,'62-112',20,20,'72-92','62'))

    def test_reciprocal_competitors(self):
        def row(sp,x,y,n):
            return [sp,x,'tx'+x,200,y,'tx'+y,200,'+',n,200,0,200,0,200]
        data=[row('yakuba','y','e',200),row('erecta','e','y',200)]
        with TemporaryDirectory() as tmp:
            p=Path(tmp)
            write(p/'hits.tsv.gz',FIELDS,[])
            for n,want in [(179,1),(180,0),(200,0)]:
                write(p/'coding.paf.tsv.gz',LINKS,data+[row('yakuba','y','e2',n)])
                score(p,p)
                self.assertEqual(len(list(read(p/'rbh.tsv',RBH))),want)

    def test_curated_coding_risk(self):
        hit=['FBte1',1,201,'+','yakuba','g','tx',80,200,120,2,1,'n/a']
        self.assertEqual(cautions([hit,hit])[0][-1],'FBte1')
        hit[9]=119
        self.assertEqual(cautions([hit]),[])
        hit[-1]='putative transposase'
        self.assertEqual(cautions([hit])[0][-1],'TE_LIKE')


if __name__=='__main__':
    unittest.main()
