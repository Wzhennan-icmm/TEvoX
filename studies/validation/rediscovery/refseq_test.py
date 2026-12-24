"""Unit checks for the independent RefSeq review, without raw assemblies."""
import gzip
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import refseq as r
import refseq_models as models


def feature(kind, a, b, tx='x'):
    return dict(feature=kind, start=a, end=b, strand='-', gene='g', transcript=tx)


class Refseq(unittest.TestCase):
    def setUp(self):
        self.h = dict(contig='c', start=100, end=150, strand='-')
        self.region = feature('region', 0, 300)

    def test_reciprocal_strand_and_error(self):
        # Input is on the forward assembly strand; inversion is allowed in both directions.
        def check(**changes):
            return r.verdict(self.h, self.h, dict(self.h, **changes), 'LONG', 'LONG')
        self.assertEqual(check(end=155), ('RETURN', 5))
        self.assertEqual(check(end=156), ('DISPLACED', 6))
        self.assertEqual(check(strand='+'), ('DISPLACED', '.'))
        self.assertEqual(check(contig='other'), ('DISPLACED', '.'))
        self.assertEqual(r.verdict(self.h, None, None, 'MULTIPLE', None)[0], 'FWD_MULTIPLE')

    def test_coding_gap_requires_same_parent(self):
        with TemporaryDirectory() as tmp:
            gff = Path(tmp)/'anno.gff.gz'
            with gzip.open(gff, 'wt') as f:
                for kind, transcript in [('exon', 'one'), ('CDS', 'two')]:
                    for start, end in [(0, 100), (150, 200)]:
                        f.write(f'c\t.\t{kind}\t{start+1}\t{end}\t.\t-\t.\tgene=g;Parent={transcript}\n')
            rows = [dict(zip(r.INTERVAL, row)) for row in r.subset(gff, 'yakuba', {'k': self.h})]
        tested = r.context(self.h, rows+[self.region])
        self.assertEqual(tested['context'], 'INTRON')
        self.assertEqual(tested['edge_distance'], 0)
        self.assertEqual((tested['splice_5bp'], tested['coding_5bp']), (1, 0))

    def test_alt_exons_count_union(self):
        rows = [self.region, feature('exon', 81, 104), feature('exon', 97, 105, 'y'),
                feature('coding_intron', 104, 154), feature('intron', 30, 207, 'z')]
        tested = r.context(self.h, rows)
        self.assertEqual((tested['context'], tested['exon_bp']), ('EXON', 5))
        self.assertEqual((tested['intronic'], tested['coding_intron']), (1, 0))
        self.assertEqual((tested['coding_5bp'], tested['edge_distance']), (1, 4))

    def test_region_required_and_half_open(self):
        rows = [feature('exon', 60, 100), feature('CDS', 150, 170)]
        with self.assertRaises(ValueError):
            r.context(self.h, rows)
        self.assertEqual(r.context(self.h, rows+[self.region])['context'], 'INTERGENIC')

    def test_model_support_not_inferred_from_phase(self):
        with TemporaryDirectory() as tmp:
            d = Path(tmp)
            r.write(d/'splice.tsv', 'locus_id yakuba_tx erecta_tx reciprocal_both'.split(), [('G', 'tx', 'tx', '.')])
            r.write(d/'transfer.tsv', ('locus_id sample call coding_5bp tx gcf_contig '
                    'gene_strand intron_start intron_end').split(),
                    [('G', s, 'RETURN', 1, 'tx', 'c', '-', 100, 150) for s in r.FLY])
            rows = [['G', s, 'tx', 'c', '-', 100, 150, 0, n, '100', 1, 0, 0, 12, 12]
                    for s, n in zip(r.FLY, [47, '.'])]
            r.write(d/'model_features.tsv', models.FIELDS, rows)
            models.score(d, d)
            record, = r.read(d/'models.tsv')
            self.assertEqual(record['coding_consistent'], '1')
            self.assertEqual(record['disruptive_both'], '1')
            self.assertEqual(record['with_transcript_support'], '0')
            rows[1][2] = 'other'
            r.write(d/'model_features.tsv', models.FIELDS, rows)
            with self.assertRaises(ValueError):
                models.score(d, d)

    def test_duplicate_placements_reject(self):
        with TemporaryDirectory() as tmp:
            d = Path(tmp)
            hit = ['k', 4450, 0, 4450, '+', 'c', 5000, 0, 4450, 4450, 4450, 60, 'tp:A:P', 'cg:Z:4450=']
            r.write(d/'q.tsv', ['locus_id', 'extraction'], [('k', 'OK')])
            with gzip.open(d/'q.paf.gz', 'wt') as out:
                for tag in ('tp:A:P', 'tp:A:S'):
                    hit[-2] = tag
                    print(*hit, sep='\t', file=out)
            self.assertEqual(r.transfer(d, 'q', {'k': self.h}), ({}, {'k': 'MULTIPLE'}))


if __name__ == '__main__':
    unittest.main()
