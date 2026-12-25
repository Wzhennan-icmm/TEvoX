"""Check spot-to-hole structure and accession provenance, without inferring new alleles."""
import csv
import gzip
import json
from collections import Counter, defaultdict
from pathlib import Path
import shutil
import sys

RUN='SRR12277927'
ALT='SRR15312079'
N=54494


def rows(f):
    with (gzip.open(f,'rt') if f.suffix=='.gz' else f.open()) as h:
        yield from csv.DictReader(h,delimiter='\t')


def save(f,header,records):
    with f.open('w') as h:
        w=csv.writer(h,delimiter='\t',lineterminator='\n')
        w.writerow(header.split())
        w.writerows(records)


def extract(a,alt,d):
    d.mkdir(exist_ok=True)
    for name in ('tax7245.tsv','SAMN15573791.tsv','assemblies.tsv'):
        shutil.copyfile(a/'runs'/name,d/name)
    source=a/'reads'/RUN
    shutil.copyfile(a/'metadata'/(RUN+'.json'),d/(RUN+'.json'))
    shutil.copyfile(alt/(ALT+'.json'),d/(ALT+'.json'))
    with gzip.open(d/'ids.tsv.gz','wt') as h:
        print('id',file=h)
        for row in rows(source/'spots.tsv.gz'):
            print(row['id'],file=h)
    sel=['id','query','result','strand','start','end']
    save(d/'alignments.tsv',' '.join(sel),
         ([x[k] for k in sel] for x in rows(source/'alignments.tsv')))


def movies(src,run):
    meta,=json.loads((src/(run+'.json')).read_text())['result']
    if meta['bundle']!=run or meta['status']!=200:
        raise ValueError('Unexpected metadata')
    data=[]
    for obj in meta['files']:
        name=obj['name']
        if name.endswith('.bax.h5'):
            base,part,_,_=name.rsplit('.',3)
            data.append((obj['object'],base,int(part)))
    if not data or any(sorted(p for _,m,p in data if m==z)!=[1,2,3] for _,z,_ in data):
        raise ValueError('incomplete movie parts')
    return data


def audit(src,d):
    d.mkdir(exist_ok=True)
    files=movies(src,RUN)
    others=movies(src,ALT)
    if {m for _,m,_ in files}&{m for _,m,_ in others}:
        raise ValueError('duplicate movie')
    runs={x['run_accession']:x for x in rows(src/'tax7245.tsv')}
    if int(runs[RUN]['read_count'])!=len(files)*N or len(files)!=48:
        raise ValueError('unexpected number of spots')
    if 'pooled females' not in runs[RUN]['sample_title']:
        raise ValueError('check sample metadata')
    counts=Counter()
    ids={}
    for r in rows(src/'ids.tsv.gz'):
        spot,hole,clip,locus=r['id'].split('_')
        i,offset=divmod(int(spot)-1,N)
        if not 0<=i<12 or spot in ids or int(hole)!=(files[i][2]-1)*N+offset:
            raise ValueError('spot order or hole mismatch')
        ids[spot]=r['id']
        counts[i]+=1
    if len(ids)!=7116 or len(counts)!=12:
        raise ValueError('missing prefilter rows')
    save(d/'sections.tsv','section first_spot last_spot checked object inferred_movie bax_part',
         ([i+1,i*N+1,(i+1)*N,counts[i],*files[i]] for i in sorted(counts)))
    records=defaultdict(list)
    for r in rows(src/'alignments.tsv'):
        if r['id'] in ('F0023','F0024') and r['result'] in ('LONG','OPPOSING_LENGTH'):
            if ids[r['query'].split('_')[0]]!=r['query']:
                raise ValueError('unknown query')
            records[r['id'],r['query']].append(r)
    summary=[]
    for (k,q),group in sorted(records.items()):
        spot,hole=q.split('_')[:2]
        i=(int(spot)-1)//N
        state=','.join(sorted({r['result'] for r in group}))
        strands=''.join(sorted({r['strand'] for r in group}))
        summary.append([k,int(spot),int(hole),state,len(group),strands,
                        i+1,files[i][2],files[i][1]])
    save(d/'support.tsv','id spot hole state placements strands section bax_part inferred_movie',sorted(summary))
    # Sensitivity using alpha.22 cutoffs only. Exclude multi-placement spots.
    stress=[]
    for locus in sorted({r[0] for r in summary}):
        members=[r for r in summary if r[0]==locus and r[4]==1]
        if len({r[2] for r in members})!=len(members):
            raise ValueError('repeated hole at a focal locus')
        for mode,index in [('section',6),('inferred_movie',8)]:
            for omitted in sorted({r[index] for r in members}):
                counts=Counter((r[3],r[5]) for r in members if r[index]!=omitted)
                plus,minus,altplus,altminus=[counts[state,z] for state in
                                             ('LONG','OPPOSING_LENGTH') for z in '+-']
                passes=min(plus,minus,altplus,altminus)>0 and min(plus+minus,altplus+altminus)>=3
                stress.append([locus,mode,omitted,plus,minus,altplus,altminus,int(passes)])
    save(d/'omit.tsv','id mode omit long_pos long_neg opposing_pos opposing_neg both_bidirectional_ge3',stress)
    groups=defaultdict(list)
    for r in runs.values():
        groups[r['sample_accession']].append(r)
    material=[]
    for sample,rr in sorted(groups.items()):
        stock={r['strain'] or r['isolate'] for r in rr}
        name,=stock
        tier=('OBSERVED_POOL' if sample==runs[RUN]['sample_accession'] else
              'SAME_STOCK' if name in ('Tai18E2','14021-0261.01') else 'OTHER_LABEL')
        material.append([sample,name,tier,len(rr),sum(int(r['base_count']) for r in rr)])
    save(d/'samples.tsv','sample label tier runs reported_bases',material)


if __name__=='__main__':
    {'extract':extract,'audit':audit}[sys.argv[1]](*map(Path,sys.argv[2:]))
