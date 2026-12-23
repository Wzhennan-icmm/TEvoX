"""Keep alternative elegans representations and their tree fits separate."""
from pathlib import Path
from fit import read, key, joint, fit
import sys


def compare(base,out):
    aliases = {r['contig'] for r in read(base/'aliases.tsv')}
    main = {key(r):r for r in read(base/'real/combined.tsv') if r['genome_id']=='elegans'}
    alt = {key(r):r for r in read(base/'alternate/combined.tsv') if not r['locus_id'].startswith('U')}
    if any(r['contig'] in aliases for r in alt.values()):
        raise ValueError('inherited placement on an excluded sequence')
    records=[]
    for k in sorted(set(main) | set(alt)):
        one,two = main.get(k),alt.get(k)
        if not one or not two:
            status = 'ALT_ONLY' if two else 'FULL_ONLY'
        else:
            status = 'AGREE' if all(one[f]==two[f] for f in ('state','contig','strand','start','end')) else 'CHANGE'
        hit = two or one
        records.append((*k,status,hit['contig'],hit['start'],hit['end'],hit['strand'],hit['state']))
    calls = read(base/'middle/combined.tsv')
    calls += [r for r in read(base/'real/combined.tsv') if r['genome_id']=='droAna2']
    calls += list(alt.values())
    fit(base,out,[('alternate',read(base/'inputs/seed.tsv'),calls)],('all','strict','far','far_strict'))
    joint.write(out/'differences.tsv','locus_id target comparison contig start end strand state'.split(),records)


if __name__=='__main__':
    compare(*map(Path,sys.argv[1:]))
