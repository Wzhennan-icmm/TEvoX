"""Trace old coding conflicts through the selected exonic alignments."""
from collections import defaultdict
import csv
from pathlib import Path
import sys
from transcripts import CHECK, MODELS, RAW, parse, pieces, read, write

KEYS = 'locus_id species gene transcript reference contig start end core_start core_end'.split()
MAP = 'strand body_paired body_matched body_ref core_paired core_matched core_ref junctions_ref'.split()


def live(root,bundle):
    old=root/'a19/copies/bundle/coding'
    refs=defaultdict(set)
    with (old/'reference_summary.tsv').open() as f:
        for r in csv.DictReader(f,delimiter='\t'):
            refs[r['locus_id'],r['species']].add(r['reference'])
    rows=[]
    with (old/'coding.tsv').open() as f:
        for r in csv.DictReader(f,delimiter='\t'):
            if r['assembly']!='GCF':
                continue
            r['transcript']=r['transcript'].removeprefix('rna-')
            for ref in refs[r['locus_id'],r['species']]:
                r['reference']=ref
                rows.append(tuple(r[k] for k in KEYS))
    write(bundle/'controls.tsv',KEYS,sorted(set(rows)))
    score(bundle,bundle)


def project(model,runs,row,sites):
    if row[5]!=model[3] or row[2]!=model[2]:
        raise ValueError('control model mismatch')
    coords=[]
    for a,b in parse(model[5]):
        coords.extend(range(a,b) if model[4]=='+' else range(b-1,a-1,-1))
    pairs={coords[q]:(p,v) for q,p,v in runs}
    refs={q:p for q,p,v in runs}
    def window(left,right):
        hits=[pairs[q] for q in range(int(left),int(right)) if q in pairs]
        if not hits:
            return (0,0,'.')
        pos=sorted(p for p,v in hits)
        span=f'{pos[0]}-{pos[-1]+1}'
        return len(pos),sum(v for p,v in hits),span
    joins=','.join(str(max(refs[q-1],refs[q])) for q in sites) or '.'
    return (*window(*row[6:8]),*window(*row[8:10]),joins)


def score(src,out):
    # Include every alpha.19 transcript and reference combination, even if
    # an isoform was not selected or no retained alignment meets the cutoff.
    keys=defaultdict(list)
    for row in read(src/'controls.tsv',KEYS):
        keys[row[1],row[3],row[4]].append(tuple(row))
    models={(r[0],r[1]):r for r in read(src/'models.tsv.gz',MODELS)}
    selected={}
    for r in read(src/'audit.tsv.gz',CHECK):
        if (r[4],r[6],r[0]) in keys:
            selected[r[4],r[6],r[0],int(r[1]),int(r[2]),r[3]]=r
    rows=defaultdict(list)
    for rec in read(src/'alignments.tsv.gz',RAW):
        k=rec[4],rec[5],rec[0]
        if k not in keys:
            continue
        for runs in pieces(rec):
            target=selected.get((*k,runs[0][1],runs[-1][1]+1,rec[3]))
            if target is None:
                continue
            a,b=sorted([runs[0][0],runs[-1][0]])
            if (a,b+1)!=(int(target[7]),int(target[8])):
                continue
            sites=[] if target[-1]=='.' else map(int,target[-1].split(','))
            sites=list(sites)
            for row in keys[k]:
                rows[row].append((rec[3],*project(models[k[:2]],runs,row,sites)))
    result=[]
    for controls in keys.values():
        for row in controls:
            hits=rows[row] or [('.',0,0,'.',0,0,'.','.')]
            result.extend((*row,*hit) for hit in set(hits))
    write(out/'projection.tsv',KEYS+MAP,sorted(result))


if __name__=='__main__':
    {'live':live,'score':score}[sys.argv[1]](*map(Path,sys.argv[2:]))
