"""Audit flanks against RepeatMasker annotations and new cross-species alignments."""
from argparse import ArgumentParser
from collections import defaultdict
import csv
import gzip
from pathlib import Path
import sys

from copy_summary import HERE, keyed, table, digest
sys.path.insert(0,str(HERE.parent/'bridge'))
from te_anchor import counts


def coords(row):
    return int(row['start']),int(row['end'])


def pairs(folder):
    y = keyed(folder/'GCA_047112585/audit.tsv')
    e = keyed(folder/'GCA_047116545/audit.tsv')
    return {k:(y[k],e[k]) for k in y if y[k]['contig']!='.' and e[k]['contig']!='.'}


def extract(folder,source):
    """Retain all overlaps for the prescribed flanks, not just best alignments."""
    chosen = pairs(folder)
    regions, lookup = defaultdict(set),defaultdict(list)
    for y,e in chosen.values():
        for r in (y,e):
            regions[r['contig']].add(coords(r))
        lookup[y['contig'],e['contig']].append((coords(y),coords(e)))
    (folder/'chromosomes.tsv').write_bytes((source/'chromosomes.tsv').read_bytes())
    with (source/'te.bed').open() as f, (folder/'overlap.bed').open('x') as out:
        for line in f:
            _,c,x,y,_ = line.split('\t')
            if any(int(x)<b+1200 and int(y)>a-1200 for a,b in regions[c]):
                out.write(line)
    with gzip.open(source/'ye.paf.gz','rt') as f, gzip.open(folder/'host.paf.gz','xt') as out:
        for line in f:
            p = line.rstrip().split('\t')
            hits = lookup.get((p[0],p[5]),())
            if not hits or not 30<=int(p[11])<=254 or 'tp:A:P' not in p:
                continue
            if any(int(p[2])<=a-1200 and int(p[3])>=b+1200 and
                   int(p[7])<=x-1200 and int(p[8])>=y+1200 for (a,b),(x,y) in hits):
                out.write(line)
    table(folder/'host_inputs.tsv',[dict(file=s,sha256=digest(source/s))
          for s in ['ye.paf.gz','te.bed','chromosomes.tsv']])


def coverage(records,a,b):
    return len({i for x,y,_ in records for i in range(max(x,a),min(y,b))})


def summarize(folder,out):
    panel = keyed(folder/'panel.tsv')
    annotation,chrom = defaultdict(list),{}
    with (folder/'chromosomes.tsv').open() as f:
        for r in csv.DictReader(f,delimiter='\t'):
            chrom[r['contig']] = r['element']
    with (folder/'overlap.bed').open() as f:
        for _,c,a,b,name in csv.reader(f,delimiter='\t'):
            annotation[c].append((int(a),int(b),name))
    alignments = defaultdict(list)
    with gzip.open(folder/'host.paf.gz','rt') as f:
        for line in f:
            p = line.rstrip().split('\t')
            alignments[p[0],p[5]].append(p)
    calls = []
    for lid,(y,e) in pairs(folder).items():
        r = dict(locus_id=lid,family=panel[lid]['family'],labels=panel[lid]['labels'],prior=panel[lid]['host'],
                 reciprocal=int(y['status']==e['status']=='PASS'))
        reasons = []
        for tag,site in [('yak',y),('ere',e)]:
            c = site['contig']
            matches = annotation[c]
            a,b = coords(site)
            te,left,right = (coverage(matches,x,z) for x,z in [(a,b),(a-1200,a),(b,b+1200)])
            detail = dict(contig=c,element=chrom.get(c,'.'),start=a,end=b,body_bp=te,left_bp=left,
                          right_bp=right,enclosed=','.join(f'{n}@{x}-{z}' for x,z,n in matches
                                                        if x<=a and z>=b) or '.')
            r.update({tag+'_'+k:v for k,v in detail.items()})
            if te<.8*(b-a):
                reasons.append(tag+'_BODY')
            if max(left,right)>240:
                reasons.append(tag+'_FLANK')
        if r['yak_element']=='.' or r['ere_element']!=r['yak_element']:
            reasons.append('MULLER')
        evidence = [counts(p,coords(y),coords(e)) for p in alignments[y['contig'],e['contig']]]
        evidence = [c for c in evidence if c is not None]
        r['spans'] = len(evidence)
        r['matches'] = ','.join(map(str,evidence[0])) if len(evidence)==1 else '.'
        if len(evidence)!=1 or min(evidence[0][1:3])<70 or min(evidence[0][::3])<280:
            reasons.append('CROSS')
        r['failures'] = ','.join(reasons) or '.'
        calls.append(r)
    table(out/'host.tsv',calls)


if __name__=='__main__':
    p = ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--source',type=Path,help='Unfiltered GCA WGA and RepeatMasker files')
    args = p.parse_args()
    if args.source:
        extract(args.folder,args.source)
    summarize(args.folder,args.out)
