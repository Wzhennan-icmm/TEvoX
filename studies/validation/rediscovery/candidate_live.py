"""Capture HSP evidence for independent genome nominations, without bases."""
from pathlib import Path
import csv
import gzip
import subprocess
import sys
import tempfile
from focus import read
from tevox_relic import BLAST, Hit, convert, write


def run(out, label, query, ref, maximum, dust):
    cmd = ['blastn', '-task', 'blastn', '-subject', str(ref), '-query', str(query),
           '-word_size', '7', '-dust', dust, '-soft_masking', 'true',
           '-reward', '1', '-penalty', '-1', '-gapopen', '3', '-gapextend', '2',
           '-evalue', '1e-5', '-max_hsps', '5', '-max_target_seqs', str(maximum),
           '-outfmt', BLAST]
    with gzip.open(out/(label+'.tsv.gz'), 'wt') as dest, subprocess.Popen(
            cmd, stdout=subprocess.PIPE, text=True) as p:
        writer = csv.writer(dest, delimiter='\t', lineterminator='\n')
        writer.writerow((*Hit._fields, 'evalue', 'identity'))
        for row in csv.reader(p.stdout, delimiter='\t'):
            writer.writerow((*convert(row), row[8], row[9]))
        if p.wait():
            raise RuntimeError('BLAST error')
    print(label, 'complete', flush=True)


def search(genome, library, history, out):
    out.mkdir()
    with tempfile.TemporaryDirectory() as tmp:
        core = Path(tmp)/'body.fa'
        context = Path(tmp)/'context.fa'
        lengths = []
        with core.open('w') as c, context.open('w') as f:
            for arm in ((genome, genome/'rescue') if (genome/'rescue').exists() else (genome,)):
                for r in read(arm/'alleles.tsv'):
                    q = r['locus_id']+'.'+r['sample']
                    lengths.append((q, len(r['left']), len(r['body']), len(r['right'])))
                    print('>'+q, r['body'], sep='\n', file=c)
                    print('>'+q, r['left']+r['body']+r['right'], sep='\n', file=f)
        write(out/'lengths.tsv', 'query left body right'.split(), lengths)
        run(out, 'core', core, library, 5306, 'yes')
        run(out, 'host', context, library, 5306, 'yes')
        run(out, 'history', core, history, 50, 'no')
        run(out, 'sensitive', core, library, 5306, 'no')


if __name__ == '__main__':
    search(*map(Path, sys.argv[1:]))
