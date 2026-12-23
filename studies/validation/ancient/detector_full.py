"""Post-screen exhaustive local alignments of P09/P10 with all 134 pairs in the penalty."""
import argparse
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT/'scripts'), str(ROOT/'studies/validation/references')]
import tevox_ancient as ancient
from library import emit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('results','detector','output'):
        parser.add_argument('--'+name, type=Path, required=True)
    parser.add_argument('--reference', help='inspect just this ID, retaining the full library penalty')
    parser.add_argument('--scanner', type=Path, default=ancient.SCANNER)
    args = parser.parse_args()
    library = ancient.sequences(args.results/'library.fa')
    queries = ancient.sequences(args.results/'queries.fa')
    pairs = ancient.read_pairs(args.detector/'old-pairs.tsv')
    blocked = set((args.detector/'excluded.txt').read_text().split())
    bases = sum(len(queries[key]) for ids in pairs.values() for key in ids)
    cutoff = math.log2(2*sum(map(len, library.values()))*bases/.05)
    focus = ['P09', 'P10']
    subset = {s:queries[s] for k in focus for s in pairs[k]}
    references = {args.reference: library[args.reference]} if args.reference else library
    raw = ancient.scan(references, subset, args.scanner.resolve(), exhaustive=True)
    rows = []
    for locus in focus:
        a, b = pairs[locus]
        result, _ = ancient.classify(a, b, raw, subset, cutoff, blocked)
        maxima = [max((h.bits for hits in raw[key].values() for h in hits), default=0) for key in (a,b)]
        rows.append([locus,a,b,*result,*(round(x,4) for x in maxima)])
    emit(args.output, ancient.COLUMNS+['left_max_bits','right_max_bits'],rows)


if __name__ == '__main__':
    main()
