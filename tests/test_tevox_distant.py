"""Locus selection, translation, ambiguity, and a small offline command-line replay."""
import csv
import gzip
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
BIN = Path(os.environ.get('TEVOX_BIN', ROOT / 'tevox')).resolve()
sys.path.insert(0, str(ROOT/'scripts'))
import tevox_distant as remote


def path(cg='300=100I400=', strand='+', score=1000, mapq=60, target='x', length=700):
    return (f'q1\t800\t0\t800\t{strand}\t{target}\t1000\t100\t{100+length}\t'
            f'700\t800\t{mapq}\tAS:i:{score}\ttp:A:P\tcg:Z:{cg}').split('\t')


class ProjectionTest(unittest.TestCase):
    def setUp(self):
        self.info = (remote.Query('A', 's', 1300, 1400, 'A1', 'L1'), 1000, 1800, 3000)
        self.seq = {'x': b'A'*1000, 'y': b'T'*1000}

    def assess(self, *hits):
        return remote.assess('q1', self.info, 'B', hits, self.seq)

    def test_translation_and_both_directions(self):
        for hit, site in [(path(), 400), (path('400=100I300=', '-'), 500)]:
            r, paf = self.assess(hit)
            self.assertEqual((r['kind'], r['target_start'], r['target_end']), ('empty', site, site))
            self.assertTrue(paf.startswith('s\t3000\t1000\t1800\t'))
            self.assertTrue(paf.endswith('\tqt:Z:A1\n'))
        r, _ = self.assess(path('800=', length=800))
        self.assertEqual(r['kind'], 'presence')
        r, _ = self.assess(path('400=100I220=80X', '-', length=700))
        self.assertEqual((r['left_matches'], r['right_matches']), (100, 100))

    def test_unequal_flanks_reverse(self):
        r, _ = self.assess(path('320=80X100I300=', '-'))
        self.assertEqual((r['left_matches'], r['right_matches']), (100, 20))
        self.assertEqual(r['reason'], 'WEAK_FLANK')

    def test_ambiguity_and_missing_sequence(self):
        self.assertEqual(self.assess(path(), path(score=800, target='y'))[0]['reason'],
                         'COMPETING_PLACEMENT')
        self.assertEqual(self.assess(path(mapq=255))[0]['reason'], 'LOW_MAPPING_CONFIDENCE')
        self.assertEqual(self.assess()[0]['reason'], 'NO_BILATERAL_HIT')
        self.seq['x'] = b'A'*400 + b'N' + b'A'*599
        self.assertEqual(self.assess(path())[0]['reason'], 'TARGET_GAP_OR_EDGE')

    def test_junction_and_body(self):
        for cg, size in [('300=100I12D400=', 712), ('300=12D100I400=', 712),
                         ('300=80I420=', 720), ('360=20X20I20D400=', 800)]:
            r, paf = self.assess(path(cg, length=size))
            self.assertEqual(r['reason'], 'UNRESOLVED_BODY')
            self.assertIsNone(paf)
        with self.assertRaises(ValueError):
            self.assess(path('300=100I400M'))

    def test_conflicting_probes(self):
        for change, reason in [({'kind': 'presence'}, 'LOCUS_CONFLICT'),
                               ({'target_end': 423}, 'LOCUS_CONFLICT'),
                               ({'locus_id': 'L2'}, 'COLLIDING_LOCI'),
                               ({'locus_id': 'L2', 'target_start': 420, 'target_end': 420},
                                'COLLIDING_LOCI')]:
            one, paf = self.assess(path())
            two = dict(one, **change)
            remote.reconcile([(one, paf), (two, paf)])
            self.assertEqual([one['reason'], two['reason']], [reason, reason])


    def test_nearby_but_distinct_loci(self):
        one, paf = self.assess(path())
        two = dict(one, locus_id='L2', target_start=421, target_end=421)
        remote.reconcile([(one, paf), (two, paf)])
        self.assertEqual([one['reason'], two['reason']], ['PASS', 'PASS'])


class Replay(unittest.TestCase):
    def test_headerless_and_multipart(self):
        with TemporaryDirectory() as tmp:
            base = Path(tmp)
            (base/'genomes').write_text('# test\nA\tA.fa\tA.bed\nB\tB.fa\tB.bed\n')
            self.assertEqual(remote.manifest(base/'genomes')['A'][0], base.resolve()/'A.fa')
            (base/'B.fa').write_text('>x\n'+'A'*1000+'\n')
            aligner = base/'align'
            aligner.write_text('#!/bin/sh\n'+'echo "[M::mm_idx_stat] kmer size: 12" >&2\n'*2)
            aligner.chmod(0o755)
            with self.assertRaisesRegex(ValueError, 'multi-part'):
                remote.align(base, base/'B.fa', 'q', aligner, 1)

    def test_graph_replay(self):
        with TemporaryDirectory() as tmp:
            base = Path(tmp)
            for g in 'AB':
                (base/(g+'.fa')).write_text('>x\n'+'A'*800+'\n>z\n'+'C'*800+'\n')
            (base/'A.bed').write_text('x\t300\t400\tA1\t0\t+\tR\tDNA\n')
            (base/'B.bed').write_text('z\t200\t300\tB1\t0\t+\tR\tDNA\n')
            (base/'genomes').write_text('genome_id\tfasta\tte_annotation\n'
                                        'A\tA.fa\tA.bed\nB\tB.fa\tB.bed\n')
            (base/'original').write_text('A\tB\traw.paf\n')
            (base/'raw.paf').write_text('z\t800\t0\t800\t+\tz\t800\t0\t800\t800\t800\t60\tcg:Z:800=\n')
            aligner = base/'mock minimap2'
            hit = '\t'.join(path()).replace('1000\t100\t800', '800\t0\t700')
            aligner.write_text('#!/bin/sh\nif [ "$1" = --version ]; then echo test; '
                               'else echo "' + hit + '"; fi\n')
            aligner.chmod(0o755)

            def call(*args, success=True):
                r = subprocess.run(args, cwd=tmp, capture_output=True, text=True)
                self.assertEqual(r.returncode == 0, success, r.stderr)
                return r
            cmd = (BIN, 'graph', '--manifest', 'genomes', '--alignments')
            call(*cmd, 'original', '--output', 'native')
            with gzip.open(base/'native.states.tsv.gz', 'wb') as f:
                f.write((base/'native.states.tsv').read_bytes())
            helper = (sys.executable, '-B', remote.__file__, '--manifest', 'genomes',
                      '--states', 'native.states.tsv.gz', '--alignments', 'original',
                      '--target', 'B', '--minimap2', aligner, '--output')
            call(*helper, 'added')
            summary = json.loads((base/'added/summary.json').read_text())
            self.assertTrue(summary['run_inputs_checked'])
            self.assertEqual(summary['candidates'], {'empty': 1})
            call(*cmd, 'added/alignments.tsv', '--output', 'test')
            with (base/'test.states.tsv').open() as f:
                rows = list(csv.DictReader(f, delimiter='\t'))
            self.assertEqual([r['genome_id'] for r in rows
                              if r['state'] == 'EMPTY_SITE_CONFIRMED'], ['B'])
            call(*helper, 'added', success=False)
            call(*helper, 'none', '--scope', 'polymorphic')
            self.assertEqual(json.loads((base/'none/summary.json').read_text())['audit'], {})
            (base/'raw.paf').write_text('')
            self.assertIn('differ', call(*helper, 'wrong', success=False).stderr)


if __name__ == '__main__':
    unittest.main()
