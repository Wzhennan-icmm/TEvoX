"""Ablation: replace only reconstructed probe flanks by their single extant pivots."""
from hashlib import sha256
from pathlib import Path
import csv
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[3]/'scripts'))
import tevox_ancestor as pipeline

reconstruct = pipeline.reconstruct


def load(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def substitute(args, out, points, groups, temp):
    query = reconstruct(args, out, points, groups, temp)
    active = load(out/'queries.tsv')
    seqs = {q:bytes(seq) for q,seq in pipeline.loc.fasta_records(query)}
    pivots = {(r['locus_id'], r['node']):r['pivot'] for r in load(out/'ancestry.tsv')}
    observed = {(r['locus_id'],r['source']):seqs[r['query']] for r in active if r['kind']=='native'}
    w = pipeline.W
    with query.open('wb') as f:
        for r in active:
            locus, q, model = r['locus_id'], r['query'], r['source']
            seq = seqs[q]
            if r['kind']=='probe':
                donor = pivots[locus, model]
                if model=='root' and donor != 'A':
                    raise ValueError('unexpected inner node pivot')
                extant = observed[locus, donor]
                seq = extant[:w] + seq[w:-w] + extant[-w:]
                r['digest'] = sha256(seq).hexdigest()
            f.write(b'>'+q.encode()+b'\n'+seq+b'\n')
    with (out/'queries.tsv').open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=pipeline.FIELDS, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(active)
    return query


if __name__=='__main__':
    pipeline.reconstruct = substitute
    pipeline.main()
