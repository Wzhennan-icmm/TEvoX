"""Orientation, assignment, repeat handling and outer anchor tests."""
import csv
import gzip
import random
import shutil
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

SCRIPTS = Path(__file__).resolve().parents[1]/'scripts'
sys.path.insert(0, str(SCRIPTS))
import tevox_locate as loc


def record(name='a', source=20, target=20, strand='+', start=1000, width=1200):
    middle = '20=' if source and target else '20I' if source else '20D' if target else ''
    return list(map(str, [f'site.{name}', 2400+source, 1200-width, 1200+source+width,
                          strand, 'ctg', 9500, start, start+2*width+target,
                          2*width, 2*width+max(source,target), 60, 'tp:A:P',
                          f'cg:Z:{width}={middle}{width}=']))


def hit(source='a', length=20, target=20, **kwargs):
    r = record(source, length, target)
    h = dict(loc.trace(r, length, 20), source=source, run=1)
    h.update(kwargs)
    return h


class TestLocate(unittest.TestCase):
    def why(self, *hits):
        return loc.decide(hits, lambda *_: False)[0]

    def test_either_length_and_strand(self):
        for length in (0,20):
            for target in (0,20):
                for strand in ('+','-'):
                    row = record(source=length, target=target, strand=strand)
                    r = loc.trace(row, length, 20)
                    self.assertEqual((r['state'], r['start'], r['end'], r['strand']),
                                     ('F' if target else 'J',2200,2200+target,strand))
                    self.assertEqual([x['status'] for x in loc.distal(row,1200,r)], ['MATCH','MATCH'])

    def test_asymmetric_clipping_on_reverse_strand(self):
        row = record(strand='-')
        row[2], row[3], row[7], row[8], row[-1] = '200','2120','1300','3220','cg:Z:1920='
        h = loc.trace(row, 20, 20)
        self.assertEqual(h['start'], 2200)
        self.assertEqual([x['projected'] for x in loc.distal(row,1200,h)], [2200,2220])

    def test_near_anchor_robust_to_one_short_gap(self):
        row = record()
        row[-1] = 'cg:Z:1188=1I1231='
        row[8] = '3419'
        h = loc.trace(row,20,20)
        self.assertEqual(h['state'],'F')
        self.assertLessEqual(abs(h['start']-2200),1)
        row[-1], row[8] = 'cg:Z:1184=10I1226=', '3410'
        self.assertEqual(loc.trace(row,20,20)['state'],'?')

    def test_evidence_and_replicates(self):
        self.assertEqual(self.why(), 'NO_SPAN')
        self.assertEqual(self.why(hit(),hit(run=2)), 'SINGLE_SOURCE')
        self.assertEqual(self.why(hit(),hit('b',0)), 'CALLED')
        self.assertEqual(self.why(hit(),hit('b',0,mapq=255)), 'SINGLE_SOURCE')
        self.assertEqual(self.why(hit(),hit('b'),hit()), 'DUPLICATE_PRIMARY')
        self.assertEqual(self.why(hit(length=0),hit('b',0)), 'NO_NATIVE')
        self.assertEqual(self.why(hit(),hit('b',state='?')), 'UNCERTAIN')
        self.assertEqual(self.why(hit(),hit('b',target=0)), 'CONFLICT')
        self.assertEqual(self.why(hit(),hit('b',strand='-')), 'DISPLACED')
        self.assertEqual(self.why(hit(),hit('b',end=2229)), 'DISPLACED')
        self.assertEqual(self.why(hit(),hit('b'),hit(primary=0,contig='z')), 'COMPETITOR')
        self.assertEqual(self.why(hit(),hit('b'),hit(run=2,contig='z')), 'DISPLACED')

    def test_median_and_masks(self):
        hits = [hit(),hit('b',start=2207), hit('b',run=2,start=2207)]
        call = loc.decide(hits, lambda *_:False)[1]
        self.assertEqual((call['start'],call['sources']),(2200,'a,b'))
        with TemporaryDirectory() as temp:
            bed = Path(temp)/'mask.bed'
            bed.write_text('ctg\t0\t2181\nctg\t10\t20\n')
            self.assertEqual(loc.decide(hits,loc.mask_index(bed))[0],'MASKED')
            bed.write_text('ctg\t0\t2180\n')
            self.assertEqual(loc.decide(hits,loc.mask_index(bed))[0],'CALLED')

    def test_distal_split_alignment(self):
        local = record(start=2040,width=160)
        call = loc.trace(local,20,20)
        self.assertEqual(list(loc.distal(local,1200,call)), [])
        left = record()
        left[3], left[8], left[-1] = '450', '1450', 'cg:Z:450='
        right = record()
        right[2], right[7], right[-1] = '2000','3000','cg:Z:420='
        a = dict(next(loc.distal(left,1200,call)), source='a')
        b = dict(next(loc.distal(right,1200,call)), source='b')
        self.assertEqual(loc.distal_reason([a]), 'DISTAL_INCOMPLETE')
        self.assertEqual(loc.distal_reason([a,dict(b,source='a')]), 'DISTAL_SINGLE')
        self.assertEqual(loc.distal_reason([a,b]), 'CALLED')
        right[5] = 'other'
        wrong = next(loc.distal(right,1200,call))
        self.assertEqual(loc.distal_reason([a,b,wrong]),'DISTAL_CONFLICT')
        right[5], right[7],right[8] = 'ctg','1100','1520'
        self.assertEqual(next(loc.distal(right,1200,call))['status'],'CONFLICT')

    def test_bad_alignment(self):
        for cigar in ('2420M','2421=','0=2420=','2420=1'):
            row = record()
            row[-1] = 'cg:Z:'+cigar
            with self.assertRaises(ValueError):
                loc.trace(row,20,20)
        with self.assertRaises(ValueError):
            loc.trace(record(),0,20)
        self.assertIsNone(loc.trace(record(width=110),20,20))
        row = record()
        row[-1] = 'cg:Z:1200=20X1200='
        self.assertEqual(loc.trace(row,20,20)['state'],'?')

    def test_default_rejects_isolated_window(self):
        with TemporaryDirectory() as temp:
            root = Path(temp)
            t = root/'templates.tsv'
            t.write_text('locus_id\tgenome_id\tstart\tend\nsite\ta\t0\t20\nsite\tb\t0\t0\n')
            path = root/'aln.paf'
            with path.open('w') as f:
                for row in (record(width=180), record('b',0,width=180)):
                    print(*row, sep='\t', file=f)
            args = [sys.executable,'-B',SCRIPTS/'tevox_locate.py','--templates',t,
                    '--paf', f'target={path}']
            for name, options, expected in [('default', [], 0), ('local', ['--allow-local'], 1)]:
                subprocess.run(args+options+['--output',root/name], check=True)
                with (root/name/'calls.tsv').open() as f:
                    self.assertEqual(len(list(csv.DictReader(f,delimiter='\t'))), expected)
            dup = args+['--paf',f'other={path}','--output',root/'duplicated']
            self.assertNotEqual(subprocess.run(dup,stderr=subprocess.PIPE).returncode,0)
            self.assertFalse((root/'duplicated').exists())
            path.write_text('malformed\n')
            self.assertNotEqual(subprocess.run(args+['--output',root/'bad'],
                                               stderr=subprocess.PIPE).returncode,0)
            self.assertFalse((root/'bad').exists())

    @unittest.skipUnless(shutil.which('minimap2'), 'optional minimap2')
    def test_fasta_to_paf_replay(self):
        rng = random.Random(723)
        dna = bytes(rng.choice(b'ACGT') for _ in range(6020))
        cut = dna[:3000]+dna[3020:]
        reverse = cut.translate(bytes.maketrans(b'ACGT',b'TGCA'))[::-1]
        with TemporaryDirectory() as temp:
            root = Path(temp)
            t = root/'templates.tsv'
            t.write_text('locus_id\tgenome_id\tcontig\tstart\tend\tstrand\n'
                         'site\ta\tchr\t3000\t3020\t+\nsite\tb\tchr\t3000\t3000\t-\n'
                         'edge\ta\tchr\t4\t24\t+\nedge\tb\tchr\t4\t4\t-\n')
            args = [sys.executable,'-B',SCRIPTS/'tevox_locate.py','--templates',t]
            fastas = []
            for g,seq in [('a',dna),('b',reverse),('out',dna)]:
                path = root/(g+'.fa.gz')
                with gzip.open(path,'wb') as f:
                    f.write(b'>chr desc\n'+seq+b'\n')
                fastas.extend(['--target' if g=='out' else '--source',f'{g}={path}'])
            dest = root/'live'
            subprocess.run(args+fastas+['--sensitive','out','--output',dest],check=True)
            self.assertEqual((dest/'extraction.tsv').read_text().count('TRUNCATED'),2)
            with (dest/'calls.tsv').open() as f:
                row, = csv.DictReader(f,delimiter='\t')
            self.assertEqual((row['sources'],row['state'],row['start']),('a,b','F','3000'))
            subprocess.run(args+['--paf',f'out={dest}/out.k15.paf','--paf',f'out={dest}/out.k11.paf',
                                 '--output',root/'replay'],check=True)
            for name in ['spans','audit','calls','distal']:
                self.assertEqual((dest/(name+'.tsv')).read_bytes(),
                                 (root/'replay'/(name+'.tsv')).read_bytes())
            bad = args+fastas[2:]+['--output',root/'missing']
            self.assertNotEqual(subprocess.run(bad,stderr=subprocess.PIPE).returncode,0)
            self.assertFalse((root/'missing').exists())

    def test_cli(self):
        with TemporaryDirectory() as temp:
            root = Path(temp)
            t = root/'templates.tsv'
            t.write_text('locus_id\tgenome_id\tstart\tend\nsite\ta\t0\t20\nsite\tb\t0\t0\n')
            path = root/'aln.paf.gz'
            with gzip.open(path,'wt') as f:
                for row in (record(),record('b', 0)):
                    print(*row,sep='\t',file=f)
            args = [sys.executable, '-B', SCRIPTS/'tevox_locate.py', '--templates', t,
                    '--paf', f'target={path}', '--require-distal', '--output', root/'out']
            subprocess.run(args, check=True)
            with (root/'out'/'calls.tsv').open() as f:
                r, = csv.DictReader(f,delimiter='\t')
            self.assertEqual((r['sources'], r['state'], r['mask']),('a,b','F','.'))
            self.assertNotEqual(subprocess.run(args,stderr=subprocess.PIPE).returncode,0)
            t.write_text(t.read_text().replace('site\tb','site\ta'))
            with self.assertRaises(ValueError):
                loc.templates([t])


if __name__ == '__main__':
    unittest.main()
