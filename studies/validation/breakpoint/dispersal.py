"""Annotated and unannotated matches of short paired queries in six assemblies."""
from collections import Counter, defaultdict
from bisect import bisect_right
from itertools import accumulate
from pathlib import Path
import csv
import gzip
import random
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
from tevox_relic import VETO, write
from tevox_locate import fasta_records

TARGETS = ['dm6','droSim1','droSec1','droAna2','droYak2','droEre1']
HEADER = 'locus_id contig start end strand yak_len ere_len yak_edit ere_edit'.split()
DRAWS = 499
RADIUS = 25000


def raw(path):
    with gzip.open(path,'rt') as f:
        reader = csv.DictReader(f,delimiter='\t')
        if reader.fieldnames!=HEADER:
            raise ValueError('bad scan')
        seen = set()
        for r in reader:
            for col in ('start','end','yak_len','ere_len','yak_edit','ere_edit'):
                r[col] = int(r[col])
            key = (r['locus_id'],r['contig'],(r['end']-1)//50000)
            if (key in seen or not 0<=r['start']<r['end'] or
                    not all(19<=r[t+'_len']<=63 and 0<=3*r[t+'_edit']<=r[t+'_len'] for t in ['yak','ere'])):
                raise ValueError('duplicate or invalid bin')
            seen.add(key)
            yield r


class Annotations:
    def __init__(self, bed):
        groups = defaultdict(list)
        for line in bed.read_text().splitlines():
            c,a,b,key,_,z,fam,cls = line.split()
            groups[c].append((int(a),int(b),fam,z))
        self.index = {}
        for c,rows in groups.items():
            rows.sort()
            self.index[c] = ([r[0] for r in rows],list(accumulate((r[1] for r in rows),max)),rows)

    def label(self,c,a,b,z):
        if c not in self.index:
            return '.'
        starts,ends,rows = self.index[c]
        i = bisect_right(starts,b-1)-1
        names = set()
        touched = False
        while i>=0 and ends[i]>a:
            x,y,fam,strand = rows[i]
            i -= 1
            overlap = min(y,b)-max(x,a)
            if overlap<=0:
                continue
            if VETO.search(fam):
                return 'VETO'
            touched = True
            if 10*overlap>=9*(b-a):
                names.add(fam+('+' if strand==z else '-'))
        if len(names)==1:
            return next(iter(names))
        return 'PARTIAL' if touched else '.'


def top(counts):
    names = [(-v,name) for name,v in counts.items() if name not in ('.','PARTIAL','VETO')]
    if not names:
        return '.',0
    n,fam = min(names)
    return fam,-n


def live(fly,out):
    rng = random.Random(180621)
    maxima = defaultdict(lambda:[Counter() for i in range(DRAWS)])
    sizes = Counter()
    # Use the same shift within each contig for all contributing bins.
    with gzip.open(out/'contexts.tsv.gz','wt') as dest:
        w = csv.writer(dest,delimiter='\t',lineterminator='\n')
        w.writerow('assembly locus_id contig start end eligible label'.split())
        for t in TARGETS:
            idx = Annotations(fly/(t+'.bed'))
            lengths = {k:len(s) for k,s in fasta_records(fly/(t+'.fa'))}
            shifts = {}
            for r in raw(out/(t+'.tsv.gz')):
                if any(4*r[g+'_edit']>r[g+'_len'] for g in ('yak','ere')):
                    continue
                c,a,b,z,k = (r[x] for x in ('contig','start','end','strand','locus_id'))
                eligible = t in TARGETS[:4] and a>=RADIUS and b+RADIUS<=lengths[c]
                w.writerow([t,k,c,a,b,int(eligible),idx.label(c,a,b,z)])
                if not eligible:
                    continue
                if c not in shifts:
                    shifts[c] = [rng.choice((-1,1))*rng.randint(1000,RADIUS) for i in range(DRAWS)]
                for counts,delta in zip(maxima[k],shifts[c]):
                    counts[idx.label(c,a+delta,b+delta,z)]+=1
                sizes[k]+=1
    write(out/'null.tsv',['locus_id','eligible','draw','max_family_bins'],
          [(k,sizes[k],i,top(x)[1]) for k in sorted(maxima) for i,x in enumerate(maxima[k])])


def score(src,out):
    expected = {}
    relaxed, strict, eligible = Counter(),defaultdict(Counter),defaultdict(Counter)
    by_species = defaultdict(set)
    for t in TARGETS:
        for r in raw(src/(t+'.tsv.gz')):
            relaxed[t,r['locus_id']]+=1
            if all(4*r[g+'_edit']<=r[g+'_len'] for g in ('yak','ere')):
                expected[t,r['locus_id'],r['contig'],r['start'],r['end']]=True
    with gzip.open(src/'contexts.tsv.gz','rt') as f:
        for r in csv.DictReader(f,delimiter='\t'):
            t,k,fam = r['assembly'],r['locus_id'],r['label']
            expected.pop((t,k,r['contig'],int(r['start']),int(r['end'])))
            strict[t,k][fam]+=1
            if r['eligible']=='1':
                if t not in TARGETS[:4]:
                    raise ValueError('carrier in comparator pool')
                eligible[k][fam]+=1
                by_species[k,fam].add(t)
    if expected:
        raise ValueError('missing annotation')
    null = defaultdict(list)
    with (src/'null.tsv').open() as f:
        for k,n,i,x in list(csv.reader(f,delimiter='\t'))[1:]:
            if int(n)!=sum(eligible[k].values()) or int(i)!=len(null[k]):
                raise ValueError('incomplete null')
            null[k].append(int(x))
    universe = sorted({k for t,k in relaxed})
    if len(universe)!=15:
        raise ValueError('missing query')
    details,rows = [],[]
    for k in universe:
        for t in TARGETS:
            counts = strict[t,k]
            details.append([k,t,relaxed[t,k],sum(counts.values()),counts['.'],counts['PARTIAL'],counts['VETO'],*top(counts)])
        hits = eligible[k]
        fam,best = top(hits)
        if sum(hits.values()) and len(null[k])!=DRAWS:
            raise ValueError('missing draws')
        ge = sum(x>=best for x in null[k])
        p = (1+ge)/(1+DRAWS) if best else 1.
        adjusted = min(1.,p*len(universe))
        n = len(by_species[k,fam]) if best else 0
        decision = 'LABEL_REVIEW' if n>=2 and best>=3 and adjusted<=.05 else 'UNRESOLVED'
        rows.append([k,sum(hits.values()),hits['.'],hits['PARTIAL'],hits['VETO'],fam,best,n,p,adjusted,decision])
    write(out/'assembly.tsv','locus_id assembly relaxed strict unannotated partial veto family bins'.split(),details)
    write(out/'enrichment.tsv','locus_id eligible unannotated partial veto family bins assemblies p adjusted review'.split(),rows)


if __name__=='__main__':
    {'live':live,'score':score}[sys.argv[1]](*map(Path,sys.argv[2:]))
