"""Cross-check majority short-host units on reciprocal relative intervals."""
from collections import Counter,defaultdict
from pathlib import Path
from random import Random
import sys
from prospect_map import REL,extract,genome,read,write
from prospect_score import audit

DRAWS=1999


def similarity(seq,unit):
    n=len(unit)
    return max(sum(c==unit[(i+j)%n] for i,c in enumerate(seq)) for j in range(n))


def shuffled(seq,rng):
    # An accepted ordering corresponds to exactly one vertex string.
    # Edge copies sharing an endpoint contribute the same multiplicity
    # for every string with these transition counts.
    adj=defaultdict(list)
    for u,v in zip(seq,seq[1:]):
        adj[u].append(v)
    for _ in range(10000):
        arcs={u:rng.sample(v,len(v)) for u,v in adj.items()}
        path=[seq[0]]
        while arcs.get(path[-1]):
            path.append(arcs[path[-1]].pop())
        if len(path)==len(seq):
            return ''.join(path)
    raise RuntimeError('no complete dinucleotide shuffle')


def units(root,src):
    by_host=defaultdict(dict)
    by_unit=defaultdict(Counter)
    for r in read(src/'shift.tsv.gz'):
        if int(r['shift']):
            continue
        k,t=r['locus_id'],r['target']
        a=int(r['cut'])
        b=a+int(r['unit_offset'])*(1 if r['strand']=='+' else -1)
        c=b+int(r['unit_length'])*(1 if r['strand']=='+' else -1)
        by_host[t][k]=(r['contig'],min(b,c),max(b,c),r['strand'])
    for t,requests in by_host.items():
        seqs=extract(genome(root,t),requests)
        if requests.keys()!=seqs.keys():
            raise ValueError('missing short host')
        for k,s in seqs.items():
            by_unit[k][min(s[i:]+s[:i] for i in range(len(s)))]+=1
    for k,c in by_unit.items():
        unit,n=c.most_common(1)[0]
        if n*2>sum(c.values()):
            yield k,unit


def test(root,src):
    origin={(r['locus_id'],r['source']):r for r in read(src/'focal.tsv')}
    audit(origin,src,src)
    winners=dict(units(root,src))
    rows=[]
    for t in REL:
        requests={r['locus_id']:(r['contig'],int(r['left']),int(r['right']),r['strand'])
                  for r in read(src/'relatives.tsv') if r['relative']==t and
                  r['locus_id'] in winners and r['diagnosis'] in ('LONG_CONTEXT','VARIABLE_CONTEXT')}
        seqs=extract(genome(root,t),requests)
        if requests.keys()!=seqs.keys():
            raise ValueError('missing relative')
        for k,s in sorted(seqs.items()):
            unit=winners[k]
            observed=similarity(s,unit)
            rng=Random('prospect20.'+k+'.'+t)
            bins=Counter(similarity(shuffled(s,rng),unit) for _ in range(DRAWS))
            for score,n in sorted(bins.items()):
                rows.append([k,t,len(s),len(unit),observed,score,n])
    write(src/'shuffle.tsv','locus_id relative span period observed score count'.split(),rows)


if __name__=='__main__':
    test(*map(Path,sys.argv[1:]))
