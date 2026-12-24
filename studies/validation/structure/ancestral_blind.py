"""Frozen strictly held-out synthetic panel, with independent sequence replay."""
import argparse
from collections import defaultdict
import hashlib
from pathlib import Path
import tempfile

from ancestral_evaluate import simulations
from ancestral_live import simulate, run, score, rows, st

SEED = 21918317
RATES = (12, 20, 28)


def rebuild(panel, dest):
    """Decode column labels only for generated data, then recheck the actual bases."""
    seq = {(r[0], r[1]): r[-1] for r in panel[0]}
    output = dest/'simulation'
    projected = defaultdict(lambda: ['.']*240)
    for r in rows(output/'projections.tsv'):
        key = r['locus_id'], r['sample']
        a, b = int(r['start'])-1200, int(r['end'])-1200
        if r['strand'] == '-':
            a, b = len(seq[key])-b, len(seq[key])-a
        i, j = 120+int(r['start_offset']), 120+int(r['end_offset'])
        projected[key][i:j] = seq[key][a:b]
    usable = {(r['locus_id'], r['sample']): int(r['usable_span']) for r in rows(output/'arms.tsv')}
    loci = defaultdict(list)
    for r in rows(output/'features.tsv'):
        key = r['locus_id'], r['sample']
        if hashlib.sha256(seq[key].encode()).hexdigest() != r['sha256']:
            raise ValueError('regenerated sequence differs')
        r['usable'] = usable[key]
        loci[key[0]].append(r)
    result = []
    for k, samples in loci.items():
        book = [{} for i in range(240)]
        for r in samples:
            for i, (base, code) in enumerate(zip(projected[k, r['sample']], r['alleles'])):
                if (base == '.') != (code == '.') or book[i].setdefault(code, base) != base:
                    raise ValueError('inconsistent anonymous labels')
        st.reconstruct(k, 'deep', samples, book, [], [], result)
    (output/'blocks.fa').write_text(''.join(result))


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--replay', type=Path)
    p.add_argument('--output', type=Path, required=True)
    args = p.parse_args()
    dest = args.output
    dest.mkdir(parents=True)
    panel = simulate(SEED, RATES)
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        if args.replay:
            st.run(None, None, work/'simulation', replay=args.replay/'simulation')
            rebuild(panel, work)
        else:
            run(panel, work/'simulation', 120)
        score(panel[2], work/'simulation')
        simulations(work, work, RATES)
        for path in work.rglob('*.tsv'):
            rel = path.relative_to(work)
            if args.replay and (args.replay/rel).read_bytes() != path.read_bytes():
                raise ValueError('replay disagrees at '+str(rel))
            (dest/rel).parent.mkdir(exist_ok=True)
            (dest/rel).write_bytes(path.read_bytes())


if __name__ == '__main__':
    main()
