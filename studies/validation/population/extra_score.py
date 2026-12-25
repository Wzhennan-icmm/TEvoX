"""Offline evidence for a repeated tract at S032538."""
from extra_live import read,write,Path,sys,re,csv
from statistics import median
from itertools import combinations
from collections import defaultdict


def score(src,out):
    csv.field_size_limit(1<<22)
    spots={r['id']:r for r in read(src/'spots.tsv')}
    data=list(read(src/'pass.tsv'))
    if len(spots)!=10 or len(data)!=14:raise ValueError('unexpected F0019 cohort')
    batch=src.parent/'batch'
    if batch.is_dir():
        manifest={f.parent.name+'.'+r['id']:r['sha256'] for f in batch.glob('SRR*/spots.tsv')
                  for r in read(f)}
        if any(manifest.get(r['query'])!=r['raw_sha256'] for r in spots.values()):
            raise ValueError('spot digest mismatch')
        eligible={r['query'] for r in read(batch/'observations.tsv') if
                  r['id']=='F0019' and r['sample']=='SAMN20511701'}
        if eligible!={r['query'] for r in spots.values()}:raise ValueError('missing spots')
    distances={(r['first'],r['second']):int(r['edits'])/int(r['denominator'])
               for r in read(src/'distances.tsv')}
    align=defaultdict(list)
    for r in read(src/'maps.tsv.gz'):
        if (r['contig']!='chr3R' or r['type']!='P' or int(r['mapq'])<30 or
            int(r['tstart'])>789315 or int(r['tend'])<790527):continue
        t=int(r['tstart'])
        for size,op in re.findall('([0-9]+)([ID=X])',r['cigar']):
            n=int(size)
            if op=='I' and n>=100 and abs(t-789617)<=20:
                align[r['query']].append((int(r['matches']),t,n,r['strand'],r['mapq']))
            if op!='I':t+=n
    labels={r['reference']:r['excluded'] for r in read(src/'labels.tsv')}
    hits=defaultdict(list)
    local=defaultdict(list)
    for row in read(src/'local.tsv.gz'):
        local[row['query']].append(row)
    for tag in ['library','reference']:
        for row in read(src/(tag+'.tsv.gz')):
            hits[row['query']].append(row)
    result=[]
    for k,r in sorted(spots.items()):
        if not any(a['query']==r['query'] and a['sha256']==r['fragment_sha256'] for a in data):
            raise ValueError('missing selected pass')
        a,u,n,strand,mq=max(align[r['query']])
        pair=[distances[tuple(sorted((k,j)))] for j in spots if k!=j]
        best=max(local[k],key=lambda h:int(h['length']))
        result.append([k,r['query'],r['cut'],r['size'],strand,mq,u,n,
                       *['%.4f'%h for h in (median(pair),distances['A',k],distances['B',k])],
                       int(best['sstart'])+778999,int(best['send'])+779000,
                       best['length'],best['matches']])
    write(out/'observations.tsv',('spot query gcf_cut inserted_bp dro_strand dro_mapq dro_cut residual_bp '
          'median_pair_edits_ratio to_A to_B local_lo local_hi columns matches').split(),result)
    summaries=[]
    for k,group in sorted(hits.items()):
        row=[k]
        for cls in ('excluded','retained','pao'):
            h=[r for r in group if (r['subject'].endswith('/Pao') if cls=='pao' else
                                    int(labels[r['subject']])==int(cls=='excluded'))]
            top=max(h,key=lambda r:(int(r['qend'])-int(r['qstart']),float(r['bitscore'])),default=None)
            row.extend([top['subject'],int(top['qend'])-int(top['qstart'])+1,
                        top['matches'],top['length']] if top else ['.',0,0,0])
        summaries.append(row)
    write(out/'classification.tsv',['id',*[a+'_'+b for a in ('excluded','retained','pao')
          for b in ('reference','query_bp','matches','columns')]],summaries)
    print(len(spots),'spots, median pairwise edit fraction',
          median(distances[p] for p in combinations(sorted(spots),2)))


if __name__=='__main__':
    score(*map(Path,sys.argv[1:]))
