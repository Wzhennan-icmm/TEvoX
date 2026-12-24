"""Competing local expansions. Only counts and coordinates leave this step."""
from functools import lru_cache
from collections import defaultdict
from pathlib import Path
import csv,gzip,sys
from prospect_map import read,write,genome,extract,PARENT

RADIUS = 1050
SHIFTS = [0]+[sign*d for d in range(40,1040,10) for sign in (-1,1)]
COLS = 'locus_id target contig strand cut shift unit_length unit_offset yakuba_matches erecta_matches unit_id'.split()


def compare(y,e):
    # Count residues by repeat phase once per locus. Candidate units come
    # only from the short host, without any substitutions or indels.
    def phases(s,k):
        return [{a:s[i::k].count(a) for a in 'ACGT'} for i in range(k)]
    def match(unit,counts):
        k = len(unit)
        twice = counts+counts
        return max(sum(twice[i+j][base] for j,base in enumerate(unit)) for i in range(k))
    table = {k:(phases(y,k),phases(e,k)) for k in range(1,13)}

    @lru_cache(65536)
    def scores(unit):
        a,b = table[len(unit)]
        return match(unit,a),match(unit,b)

    def best(seq,cut):
        top = None
        for k in table:
            for start in range(cut-k,cut+1):
                unit = seq[start:start+k]
                if len(unit)!=k or set(unit)-set('ACGT'):
                    raise ValueError('invalid short-host window')
                m,n = scores(unit)
                key = min(m*len(e),n*len(y)),m*len(e)+n*len(y),-k,-abs(start-cut)
                if top is None or key>top:
                    top = key
                    answer = k,start-cut,m,n
        return answer
    return best


def measure(root,out):
    controls = defaultdict(dict)
    focal = {r['locus_id'] for r in read(out/'focal.tsv') if r['status']=='GEOMETRY_ONLY'}
    carriers = defaultdict(dict)
    for r in read(root/'a17/genome/alleles.tsv'):
        k,g = r['locus_id'],r['sample']
        if k in focal and g in PARENT:
            carriers[k][g]=r['body']
    for r in read(root/'a17/TEvoX-validation/joins/states.tsv.gz'):
        k,t=r['locus_id'],r['target']
        if k in focal and r['result']=='J':
            if r['start']!=r['end']:
                raise ValueError('nonzero short state')
            cut=int(r['start'])
            controls[t][k]=(r['contig'],cut-RADIUS,cut+RADIUS,r['strand'])
    observations = defaultdict(list)
    for t,requests in controls.items():
        seqs = extract(genome(root,t),requests)
        if requests.keys()!=seqs.keys():
            raise ValueError('incomplete short host windows')
        for k,(c,x,_,z) in requests.items():
            observations[k].append((t,c,z,x+RADIUS,seqs[k]))
    with gzip.open(out/'shift.tsv.gz','wt') as f:
        w = csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(COLS)
        for k in sorted(focal):
            best = compare(carriers[k]['yakuba'],carriers[k]['erecta'])
            unit_ids = {}
            for t,c,z,cut,s in observations[k]:
                for shift in SHIFTS:
                    length,offset,m,n = best(s,RADIUS+shift)
                    unit_id = '.'
                    if not shift:
                        i=RADIUS+offset
                        u=s[i:i+length]
                        canon=min(u[j:]+u[:j] for j in range(length))
                        unit_id=unit_ids.setdefault(canon,len(unit_ids)+1)
                    w.writerow([k,t,c,z,cut,shift,length,offset,m,n,unit_id])


if __name__=='__main__':
    measure(*map(Path,sys.argv[1:]))
