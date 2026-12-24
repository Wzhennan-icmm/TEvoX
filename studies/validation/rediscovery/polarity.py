"""Re-evaluate unmasked placements for long versus short alleles."""
from collections import defaultdict, Counter
from pathlib import Path
import sys
import gzip
import csv
from focus import loc, write, read

NEAR = ['dm6','droSim1','droSec1']
OUTSIDE = ['biarmipes','suzukii','takahashii','eugracilis','ficusphila',
           'elegans','rhopaloa','kikkawai','droAna2']


def load(d, target):
    records = defaultdict(list)
    with gzip.open(d/(target+'.tsv.gz'),'rt') as f:
        for r in csv.DictReader(f,delimiter='\t'):
            for x in ('start','end','primary','mapq','masked'):
                r[x] = int(r[x]) if r[x] else None
            if r['native']!=r['run'] or r['masked'] not in (0,1):
                raise ValueError('invalid probe flags')
            records[r.pop('locus_id')].append(r)
    return records


def resolve(rows):
    code,h = loc.decide(rows,lambda *_:any(x['masked'] for x in rows))
    if code!='CALLED':
        return code,'.','.','.','.'
    if len(rows)!=4 or not h['strong']:
        return 'PARTIAL','.','.','.','.'
    return h['state'],h['contig'],h['strand'],h['start'],h['end']


def show(xs):
    return ','.join(sorted(xs)) or '.'


def run(src, dest):
    dest.mkdir()
    groups = {r['genome_id']:r['group_id'] for r in read(src/'groups.tsv')}
    loci = {r['locus_id']:r for r in read(src/'refseq/summary.tsv') if r['tier']!='MARINA'}
    overlap = {r['locus_id']:r for r in (read(src/'genome/overlap/overlaps.tsv')+
                                           read(src/'genome/one/overlaps.tsv'))}
    if loci.keys()!=overlap.keys():
        raise ValueError('incomplete carrier controls')
    states = defaultdict(dict)
    with gzip.open(dest/'states.tsv.gz','wt') as f:
        w = csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow('locus_id target probes result contig strand start end'.split())
        for t in NEAR+OUTSIDE:
            hits = load(src/'polarity',t)
            if not hits.keys()<=loci.keys():
                raise ValueError('foreign query in '+t)
            for k in sorted(loci):
                result = resolve(hits[k])
                w.writerow([k,t,len(hits[k]),*result])
                states[k][t] = result[0]
    counts = Counter()
    table = []
    for k,r in sorted(loci.items()):
        st = states[k]
        near = {t for t in NEAR if st[t]=='J'}
        remote = {t for t in OUTSIDE if st[t]=='J'}
        joined = {groups[t] for t in remote}
        retained = {t for t,s in st.items() if s=='F'}
        risk = r['both_coding_5bp']=='1'
        old = overlap[k]
        new = all(old[x]=='.' for x in ('U','R','MARINA'))
        eligible = len(near)>=2 and len(joined)>=2 and not retained and r['both']=='1'
        if r['both']!='1':
            status = 'ASSEMBLY'
        elif retained:
            status = 'OPPOSED'
        elif len(near)<2:
            status = 'FEW_NEAR'
        elif len(joined)<2:
            status = 'FEW_OUTSIDE'
        elif risk:
            status = 'CHECK_SPLICE'
        else:
            status = 'GEOMETRY_ONLY'
        for arm in ('ALL',r['tier']):
            for name,flag in [('total',True),('near2',len(near)>=2),('external1',bool(joined)),
                              ('external2',len(joined)>=2),('retained',bool(retained)),
                              ('geometry',eligible),('splice_risk',eligible and risk),
                              ('unflagged',eligible and not risk),('unflagged_new',eligible and not risk and new)]:
                counts[arm,name]+=int(flag)
        table.append([k,r['tier'],r['both'],int(new),show(near),show(remote),show(joined),
                      show(retained),int(risk),status])
    write(dest/'geometry.tsv',('locus_id tier returned no_overlap near_J outside_J groups_J '
           'opposing_F splice_alert status').split(),table)
    write(dest/'totals.tsv','tier metric n'.split(),[(*k,n) for k,n in sorted(counts.items())])


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))
