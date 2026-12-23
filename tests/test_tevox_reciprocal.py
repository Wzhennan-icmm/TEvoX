"""Checks for independent flank return, ambiguity and conservative filtering."""
import csv
import gzip
from io import BytesIO
from pathlib import Path
import random
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

SCRIPTS = Path(__file__).resolve().parents[1]/'scripts'
sys.path.insert(0, str(SCRIPTS))
import tevox_reciprocal as rec


def hit(side='L', strand='+', contig='ctg', start=None, left=0, right=4000,
        matches=None, mapq=60):
    if start is None:
        start = 4600 if (side == 'L') == (strand == '+') else 11500
    width = right-left
    return list(map(str, [f'Q0000000.{side}',4000,left,right,strand,contig,20000,
                          start,start+width,width if matches is None else matches,width,mapq]))


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))


class Anchors(unittest.TestCase):
    def score(self, *hits, side='L', strand='+', template='+'):
        source = dict(contig='ctg',start='10000',end='10100',strand=template)
        return rec.anchor(hits,side,dict(strand=strand),source)

    def test_reverse_swaps_flanks_and_corrects_asymmetric_clipping(self):
        for call,source in [('+','-'),('-','+')]:
            for side,start in [('L',12000), ('R',5100)]:
                h = hit(side,'-',start=start,left=300,right=3500)
                status,_,offset = self.score(h,side=side,strand=call,template=source)
                self.assertEqual((status,offset), ('MATCH',0))
        self.assertEqual(self.score(hit(),strand='-',template='-')[0], 'MATCH')

    def test_offset_and_wrong_target(self):
        self.assertEqual(self.score(hit(start=3600)), ('MATCH','ctg:3600-7600:+',1000))
        for h in [hit(start=3599), hit(start=6200), hit(contig='other'), hit(strand='-')]:
            self.assertEqual(self.score(h)[0], 'CONFLICT')

    def test_missing_and_ambiguous(self):
        self.assertEqual(self.score(), ('UNMAPPED','.','.'))
        for h in [hit(right=199), hit(matches=2399)]:
            self.assertEqual(self.score(h)[0], 'UNMAPPED')
        for mq in [29,255]:
            self.assertEqual(self.score(hit(mapq=mq))[0], 'AMBIGUOUS')
        best = hit(mapq=30)
        for other in [hit(contig='alt',matches=3400),hit(strand='-'),hit(start=10000)]:
            self.assertEqual(self.score(best,other)[0], 'AMBIGUOUS')
        self.assertEqual(self.score(hit(contig='alt',matches=3399),best)[0], 'MATCH')

    def test_window_edges_and_ambiguous_sequence(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/'outer.fa.gz'
            left = b'A'*3601+b'N'*399
            right = b'C'*3600+b'N'*400
            path.write_bytes(gzip.compress(b'>o\n'+left+b'T'*2900+right+b'\n'))
            out = BytesIO()
            row = dict(start=5400,end=5500,contig='o')
            rec.extract(path,[('ok',row), ('edge',dict(row,start=5399))],out)
            self.assertEqual(out.getvalue(),b'>ok.L\n'+left+b'\n')


class ReciprocalCLI(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.templates = self.root/'templates.tsv'
        self.calls = self.root/'calls.tsv'
        header = 'locus_id\tgenome_id\tcontig\tstart\tend\tstrand'
        self.templates.write_text(header+'\n'+''.join(
            f'site\t{g}\tctg\t10000\t10100\t{s}\n' for g,s in zip('abc','+-+')))
        self.calls.write_text(header+'\tstate\tsources\tmask\n'
                              'site\tout\to\t10000\t10000\t+\tJ\ta,b,c\t.\n')
        self.replay = self.root/'replay'
        self.replay.mkdir()
        (self.replay/'queries.tsv').write_text(
            'query\t'+header+'\tsources\nQ0000000\tsite\tout\to\t10000\t10000\t+\ta,b,c\n')
        self.paf('a',hit(),hit('R'))
        self.paf('b',hit('L','-'),hit('R','-'))
        self.paf('c')

    def paf(self, genome, *hits):
        with (self.replay/(genome+'.paf')).open('w') as f:
            for h in hits:
                print(*h,sep='\t',file=f)

    def cli(self, name='out', *options, error=False):
        out = self.root/name
        cmd = [sys.executable,'-B',SCRIPTS/'tevox_reciprocal.py','--calls',self.calls,
               '--templates',self.templates,'--output',out]
        result = subprocess.run(cmd+list(options or ['--replay',self.replay]),
                                stderr=subprocess.PIPE,text=True)
        self.assertEqual(result.returncode, 2 if error else 0, result.stderr)
        if error:
            self.assertNotIn('Traceback',result.stderr)
            self.assertFalse((out/'calls.tsv').exists())
        return out

    def test_supported_and_conflict_priority(self):
        out = self.cli()
        self.assertEqual(rows(out/'calls.tsv'),rows(self.calls))
        self.assertEqual([h['result'] for h in rows(out/'anchors.tsv')],
                         ['MATCH']*4+['UNMAPPED']*2)
        self.paf('c',hit(contig='other'))
        out = self.cli('veto')
        self.assertFalse(rows(out/'calls.tsv'))
        locus, = rows(out/'loci.tsv')
        self.assertEqual((locus['result'],locus['consistent_pairs'],locus['conflicts']),
                         ('CONFLICT','2','1'))
        self.assertEqual(rows(out/'summary.tsv')[0]['conflict'],'1')

    def test_two_partial_sources_are_not_a_pair(self):
        self.paf('b',hit('R','-'))
        self.paf('c',hit(),hit('R',mapq=0))
        out = self.cli()
        self.assertFalse(rows(out/'calls.tsv'))
        locus, = rows(out/'loci.tsv')
        self.assertEqual((locus['result'],locus['consistent_pairs']),('UNRESOLVED','1'))

    def test_replay_rejects_different_index_and_absent_file(self):
        (self.replay/'c.paf').unlink()
        self.cli('missing',error=True)
        self.paf('c')
        index = self.replay/'queries.tsv'
        index.write_text(index.read_text().replace('10000','10001'))
        self.cli('changed',error=True)

    def test_replay_rejects_bad_paf(self):
        for field,value in [(0,'Q0000001.L'),(0,'Q0000000.Z'),(1,'3999'),
                            (2,'-1'),(3,'4001'),(4,'?'),(7,'-1'),(8,'20001'),
                            (9,'4001'),(11,'256')]:
            with self.subTest(field=field,value=value):
                h = hit()
                h[field] = value
                self.paf('c',h)
                self.cli(f'bad{field}_{value}',error=True)

    def test_missing_source_and_self_comparison(self):
        initial = self.calls.read_text()
        for i,sources in enumerate(['a,b,b','a,b,d','a','a,b,out','']):
            self.calls.write_text(initial.replace('a,b,c',sources))
            self.cli(f'sources{i}',error=True)
        self.calls.write_text(initial.replace('\tout\t','\ta\t'))
        self.cli('self',error=True)
        self.calls.write_text('locus_id\tgenome_id\tcontig\tstart\tend\tstrand\tstate\n'
                              'site\tout\to\t10000\t10000\t+\tJ\n')
        self.cli('header',error=True)

    def test_unusable_windows_remain_unknown(self):
        path = self.root/'gaps.fa'
        path.write_bytes(b'>o\n'+b'N'*20000+b'\n')
        options = [arg for g in ['out','a','b','c'] for arg in ['--fasta',f'{g}={path}']]
        out = self.cli('gaps',*options)
        self.assertFalse(rows(out/'calls.tsv'))
        self.assertEqual(rows(out/'loci.tsv')[0]['result'],'UNRESOLVED')
        self.assertEqual([r['result'] for r in rows(out/'anchors.tsv')],['UNMAPPED']*6)

    @unittest.skipUnless(shutil.which('minimap2'), 'optional minimap2')
    def test_live_and_replayed_full_site(self):
        self.calls.write_text(self.calls.read_text().replace('10000\t+\tJ','10100\t+\tF'))
        rng = random.Random(1739)
        dna = bytes(rng.choice(b'ACGT') for _ in range(20100))
        reverse = dna.translate(bytes.maketrans(b'ACGT',b'TGCA'))[::-1]
        opts = ['--jobs','2']
        for g,contig,seq in [('out','o',dna),('a','ctg',dna),('b','ctg',reverse),('c','ctg',dna)]:
            path = self.root/(g+'.fa')
            path.write_bytes(b'>'+contig.encode()+b'\n'+seq+b'\n')
            opts.extend(['--fasta',f'{g}={path}'])
        out = self.cli('live',*opts)
        self.assertEqual(rows(out/'calls.tsv'),rows(self.calls))
        self.assertEqual(rows(out/'loci.tsv')[0]['consistent_pairs'],'3')
        rerun = self.cli('copy','--replay',out)
        for table in out.glob('*.tsv'):
            self.assertEqual(table.read_bytes(),(rerun/table.name).read_bytes())


if __name__ == '__main__':
    unittest.main()
