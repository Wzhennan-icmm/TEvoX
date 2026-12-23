"""Reference placement, clipping, chain and competition checks."""
from importlib import import_module
import unittest

from return_windows import audit,read_window,window

project = import_module('return')
SOURCE = dict(contig='chr',strand='+',start=9000,end=9030)
ROW = dict(strand='+')


def hit(side='L',strand='+',shift=0,clip=(0,0),mq=60,chrom='chr'):
    start=3600 if (side=='L')==(strand=='+') else 10430
    a,b=clip
    width=4000-a-b
    first=start+shift+(a if strand=='+' else b)
    return list(map(str,['Q.'+side,4000,a,4000-b,strand,chrom,20000,first,
                         first+width,width,width,mq,'tp:A:P',f'cg:Z:{width}=']))


class TestReturn(unittest.TestCase):
    def test_full_four_windows(self):
        for strand in '+-':
            paf={'Q.'+side:[hit(side,strand)] for side in 'LR'}
            status,_,parts,_=audit(paf,'Q',dict(strand=strand),SOURCE)
            self.assertEqual(status,('MATCH','MATCH','MATCH',4,0,0))
            self.assertEqual([h[5] for h in parts.values()],[0]*4)

    def test_oriented_clipping(self):
        for side in 'LR':
            for strand in '+-':
                h=hit(side,strand,clip=(250,640))
                expect=(1360,1750) if side=='L' else (1750,1360)
                calls=[window([h],side,near,dict(strand=strand),SOURCE)[0]
                       for near in [True,False]]
                self.assertEqual(tuple(c[2] for c in calls),expect)
                self.assertEqual(tuple(c[5] for c in calls),(0,0))

    def test_short_and_one_sided(self):
        paf={'Q.L':[hit(clip=(1850,0))],'Q.R':[hit('R')]}
        self.assertEqual(audit(paf,'Q',ROW,SOURCE)[0][:4],('MATCH','MATCH','UNRESOLVED',3))
        self.assertIsNone(read_window(paf['Q.L'][0],'L',False))
        self.assertEqual(audit({'Q.L':[hit()]},'Q',ROW,SOURCE)[0][:3],('UNRESOLVED',)*3)

    def test_shift_and_competition(self):
        hits=[hit(),hit(shift=1350,clip=(10,0))]
        self.assertEqual(window(hits,'L',True,ROW,SOURCE)[0][0],'AMBIGUOUS')
        self.assertEqual(window([hits[1]],'L',True,ROW,SOURCE)[0][0],'CONFLICT')
        status,_,_,close=audit({'Q.L':hits,'Q.R':[hit('R')]},'Q',ROW,SOURCE)
        self.assertEqual(status[:3],('MATCH','CONFLICT','CONFLICT'))
        self.assertEqual(close,[hits[1]])
        for other in [hit(mq=29),hit(mq=255)]:
            self.assertEqual(window([other],'L',True,ROW,SOURCE)[0][0],'AMBIGUOUS')

    def test_bad_orientation_or_order(self):
        self.assertEqual(window([hit('L','-')],'L',False,ROW,SOURCE)[0][0],'CONFLICT')
        paf={'Q.L':[hit(shift=700,clip=(0,2000)),hit(shift=-700,clip=(2000,0))],
             'Q.R':[hit('R')]}
        self.assertEqual(audit(paf,'Q',ROW,SOURCE)[0][:5],('MATCH','CONFLICT','CONFLICT',4,1))

    def test_endpoint_veto_and_classification(self):
        a=dict(SOURCE,state='F')
        self.assertFalse(project.disagreement(a,dict(a,start=9008)))
        for b in [dict(a,start=9010),dict(a,strand='-'),dict(a,state='J'),dict(a,contig='x')]:
            self.assertTrue(project.disagreement(a,b))
        self.assertEqual(project.classify(['MATCH','MATCH']),'SUPPORTED')
        self.assertEqual(project.classify(['MATCH','AMBIGUOUS']),'UNRESOLVED')
        self.assertEqual(project.classify(['MATCH','MATCH','CONFLICT']),'CONFLICT')

    def test_replay_declared_and_bridge_sources(self):
        from argparse import Namespace
        from pathlib import Path
        from tempfile import TemporaryDirectory
        with TemporaryDirectory() as temp:
            root=Path(temp)
            for folder in ['baseline/short','baseline/indels','locate-distal','reciprocal','archive']:
                (root/folder).mkdir(parents=True)
            def template(g):
                return ('S1',g,'chr',9000,9030,'+')
            project.write(root/'baseline/short/calls.tsv',project.KEYS,[template(g) for g in 'ABC'])
            project.write(root/'baseline/indels/calls.tsv',project.KEYS,[])
            project.write(root/'bridges.tsv',project.KEYS,[template('X')])
            project.write(root/'locate-distal/calls.tsv',project.FIELDS,[])
            project.write(root/'reciprocal/loci.tsv','locus_id genome_id result',[])
            project.write(root/'reciprocal/queries.tsv',['query',*project.KEYS],[])
            project.write(root/'calls.tsv',project.FIELDS+['intermediates'],
                          [(*template('droAna2'),'F','A,B',1,'.','X')])
            archive=root/'archive'
            project.write(archive/'queries.tsv',['query',*project.KEYS,'sources'],
                          [('R0000000',*template('droAna2'),'A,B,C,X')])
            project.write(archive/'reuse.tsv','alpha11_query query',[])
            for src in 'ABCX':
                hs=[hit(s) for s in 'LR']
                for h in hs:
                    h[0]='R0000000.'+h[0][-1]
                (archive/(src+'.paf')).write_text(''.join('\t'.join(h)+'\n' for h in hs))
            for i,s in enumerate(['PASS','X','C']):
                if i>0:
                    p=archive/(s+'.paf')
                    p.write_text(p.read_text().replace('chr','other'))
                out=root/('test'+str(i))
                project.run(Namespace(baseline=root,bridges=root/'bridges.tsv',replay=archive,
                                      output=out,calls=[('new',root/'calls.tsv')]))
                rec,=project.load(out/'loci.tsv')
                self.assertEqual(rec['declared'],'SUPPORTED')
                self.assertEqual(rec['all'],'SUPPORTED' if i<2 else 'CONFLICT')
                self.assertEqual(rec['four'],'SUPPORTED' if i==0 else 'CONFLICT')
                self.assertEqual(len(list(project.load(out/'new.path.tsv'))),int(i==0))

    def test_corrupt_cigar(self):
        h=hit()
        h[-1]='cg:Z:3999='
        self.assertRaises(ValueError,read_window,h,'L',True)


if __name__=='__main__':
    unittest.main()
