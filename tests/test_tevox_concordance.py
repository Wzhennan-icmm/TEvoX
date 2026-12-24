"""Reciprocal evidence, boundary uncertainty, and holdout safety."""
import argparse
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import tevox_concordance as cc
import tevox_ancestor as anc


def record(strand='+',body=30):
    return dict(locus_id='X',genome_id='A',contig='chr',start='3000',
                end=str(3000+body),strand=strand,state='F' if body else 'J')


def alignment(body=30,strand='+',primary=True,start=1000,clip=0,mq=60):
    n = 4000+body
    row = ['X',n,clip,n-clip,strand,'chr',90000,start+clip,start+n-clip,n-2*clip,n-2*clip,mq,
           'tp:A:P' if primary else 'tp:A:S',f'cg:Z:{n-2*clip}=']
    return list(map(str,row))


class Concordance(unittest.TestCase):
    def test_both_states_strands(self):
        for strand in '+-':
            for size in [0,30]:
                r = cc.transfer(record(body=size),record(strand,size),[alignment(size,strand)])
                self.assertEqual(r,('MATCH',1000,1000,0,0))

    def test_competing_copy(self):
        for extra in [alignment(start=7000),alignment(primary=False,mq=0)]:
            self.assertEqual(cc.transfer(record(),record(),[alignment(),extra])[0],'COMPETITOR')

    def test_identity_orientation_location(self):
        for row,reason in [(alignment(strand='-'),'DISPLACED'),(alignment(clip=101),'WEAK'),
                           (alignment(start=1005),'MATCH'),(alignment(start=1006),'BOUNDARY'),
                           (alignment(mq=255),'WEAK'),(alignment(primary=False),'WEAK')]:
            self.assertEqual(cc.transfer(record(),record(),[row])[0],reason)
        self.assertEqual(cc.transfer(record(),record(),[])[0],'NO_SPAN')

    def test_reciprocal_required(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            cc.write(d/'queries.tsv',' '.join(cc.META),
                     [('X','X',g,'QUERY','f'*64) for g in 'AB'])
            (d/'transfer0.paf').write_text('\t'.join(alignment())+'\n')
            (d/'transfer1.paf').touch()
            tables = [{'X': record()},{'X':record()}]
            cc.evaluate(d,['A','B'],tables,{'X'})
            self.assertTrue((d/'concordance.tsv').read_text().endswith('UNRESOLVED\n'))
            tables[1]['X']=record(body=0)
            cc.evaluate(d,['A','B'],tables,{'X'})
            self.assertTrue((d/'concordance.tsv').read_text().endswith('STATE_CONFLICT\n'))

    def test_reject_same_sequences(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            for name in 'AB':
                seqs=('ACGTTGCA','TATG') if name=='A' else ('TATG','ACGTTGCA')
                (d/name).write_text('>'+name+'\n'+seqs[0]+'\n>other\n'+seqs[1]+'\n')
            cc.write(d/'empty.tsv',' '.join(cc.KEYS),[])
            args=argparse.Namespace(left=('A',d/'empty.tsv'),right=('B',d/'empty.tsv'),
                                    fasta=[(g,d/g) for g in 'AB'],replay=None)
            with self.assertRaisesRegex(ValueError,'identical assembly'):
                cc.run(args,d)

    def test_unseen_mode_never_drops_previous_veto(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            stage = d/'stage1'
            (stage/'forward').mkdir(parents=True)
            cc.write(d/'groups','genome_id group_id',[('Z','Z')])
            cc.write(d/'panel',' '.join(cc.KEYS),
                     [[r[k] for k in cc.KEYS] for r in [record(),dict(record(body=0),genome_id='B')]])
            cc.write(stage/'coordinates.tsv',' '.join(anc.loc.CALL_COLUMNS),[])
            cc.write(stage/'calls.tsv',' '.join(anc.multi.OUTPUT),[])
            cc.write(stage/'audit.tsv','locus_id genome_id status',[])
            f = stage/'forward/audit.tsv'
            cols='locus_id genome_id decision direct_status'
            cc.write(f,cols,[])
            a = argparse.Namespace(templates=[d/'panel'],groups=d/'groups',run=d,
                                   stage=1,target=['Z'],fasta=None,unseen_targets=True)
            self.assertEqual(anc.read_panel(a)[-1],set())
            a.unseen_targets=False
            with self.assertRaisesRegex(ValueError,'incomplete'):
                anc.read_panel(a)
            cc.write(f,cols,[('X','Z','VETO','COMPETITOR')])
            self.assertEqual(anc.read_panel(a)[-1],{('X','Z')})
            a.unseen_targets=True
            with self.assertRaisesRegex(ValueError,'prior forward audit'):
                anc.read_panel(a)


if __name__=='__main__':
    unittest.main()
