"""Masked, flank-only ascertainment of short periodic tracts in annotated TE copies."""
from collections import defaultdict,Counter
from pathlib import Path
import hashlib
import random
import sys
from tempfile import TemporaryDirectory

from replicate_study import tool, write, single, read
from tevox_locate import fasta_records
from tevox_relic import VETO
from tevox_period import rate

GENOMES = 'dm6 droAna2 droYak2 droEre1 droSim1 droSec1'.split()


def rc(s):
    return s.translate(str.maketrans('ACGT','TGCA'))[::-1]


def words(s):
    return {min(x,rc(x)) for i in range(len(s)-14) for x in [s[i:i+15]]
            if len(set(x))>=3 and max(x.count(z) for z in 'ACGT')<10}


def elements(fly,name):
    spans = defaultdict(list)
    for line in (fly/(name+'.bed')).read_text().splitlines():
        c,x,y,key,_,z,fam,_ = line.split()
        spans[c].append((int(x),int(y),key,z,fam))
    families = defaultdict(list)
    for chrom,seq in fasta_records(fly/(name+'.fa')):
        ranges = sorted(spans.pop(chrom,[]))
        end = 0
        for i,(a,b,key,z,fam) in enumerate(ranges):
            last,end = end,max(end,b)
            after = ranges[i+1][0] if i+1<len(ranges) else len(seq)
            if b-a<400 or a-last<48 or after-b<48 or VETO.search(fam):
                continue
            body = seq[a:b].decode()
            left,right = seq[max(a-160,last):a].decode(),seq[b:min(b+160,after)].decode()
            if set(left+body+right)-set('ACGT'):
                continue
            if z=='-':
                body,left,right = rc(body),rc(right),rc(left)
            families[fam].append((key,body,chrom,a,b,words(left),words(right)))
    for fam,rows in sorted(families.items()):
        if len(rows)<6:
            continue
        keep = []
        for r in sorted(rows,key=lambda r:(-len(r[1]),r[0])):
            if len(r[5])<12 or len(r[6])<12:
                continue
            if any((r[2]==x[2] and max(x[3]-r[4],r[3]-x[4])<50000)
                   or (r[5]&x[5] and r[6]&x[6]) for x in keep):
                continue
            keep.append(r)
        if len(keep)>=6:
            yield fam,keep


def offsets(arm,seq,shift):
    hits = set()
    for i in range(0,60,10):
        word = arm[i:i+10]
        pos = seq.find(word)
        while pos!=-1:
            hits.add(pos-i-shift)
            pos = seq.find(word,pos+1)
    return hits


def place(a,b,seq):
    candidates = offsets(a,seq,0)&offsets(b,seq,108)
    hits = []
    for j in candidates:
        if 0<=j<=len(seq)-168:
            left = sum(x==y for x,y in zip(a,seq[j:j+60]))
            right = sum(x==y for x,y in zip(b,seq[j+108:j+168]))
            if min(left,right)>=45:
                hits.append((left+right,j+60))
    hits.sort(reverse=True)
    if len(hits)==1 or (hits and hits[0][0]>hits[1][0]):
        return hits[0][1]
    return None


def collect(fly):
    for name in GENOMES:
        tested = 0
        for fam,group in elements(fly,name):
            tested+=1
            first,*pool = group
            template = first[1]
            best = None
            for x in range(60,len(template)-107,6):
                k,agreement,valid = rate(template[x:x+48])
                if not valid:
                    continue
                hits = []
                for r in pool:
                    pos = place(template[x-60:x],template[x+48:x+108],r[1])
                    if pos is not None:
                        hits.append((r[0],pos,r[1][pos:pos+48]))
                rank = (len(hits),agreement,-x)
                if len(hits)>=5 and (not best or rank>best[0]):
                    best = (rank,k,hits)
            if best:
                rank,k,hits = best
                hits.sort(key=lambda r:hashlib.sha256(r[0].encode()).digest())
                yield name,fam,first[0],-rank[2],k,hits
        print(name,tested,flush=True)


def live(fly,out):
    out.mkdir()
    rng = random.Random(190714)
    placements,truth,rows = [],[],[]
    for i,(name,fam,pivot,x,k,hits) in enumerate(collect(fly)):
        key = 'N%04d'%i
        for j,(ident,pos,seq) in enumerate(hits):
            placements.append((key,name,fam,pivot,x,k,ident,pos,'query' if j<2 else 'copy'))
        for d in range(9):
            idx = list(range(48))
            if d:
                for p in range(k):
                    cells = idx[p::k]
                    rng.shuffle(cells)
                    idx[p::k] = cells
            qs = []
            locus = key+'_'+str(d)
            for j,(ident,pos,seq) in enumerate(hits):
                if j<2:
                    qs.append(''.join(seq[t] for t in idx))
                    rows.append((locus,ident,ident,'.','query',qs[-1]))
                else:
                    rows.append((locus,ident,ident,fam,'copy',seq))
            truth.append([locus,'observed' if d==0 else 'shuffle',fam,*single(*qs,hits[2][2])])
    write(out/'placements.tsv','id assembly family pivot offset lag sample center role'.split(),placements)
    write(out/'truth.tsv','locus_id group family single18 one19'.split(),truth)
    with TemporaryDirectory(dir=out) as tmp:
        for name,selected in [('observed',True),('shuffle',False)]:
            path = Path(tmp)/name
            write(path,tool.INPUT,(r for r in rows if r[0].endswith('_0')==selected))
            dest = out/name
            dest.mkdir()
            tool.prepare(path,dest,True)
            tool.replay(dest)
    score(out,out)


def score(src,out):
    truth = list(read(src/'truth.tsv'))
    stats = []
    for group in ('observed','shuffle'):
        data = {r['locus_id']:r for r in read(out/group/'summary.tsv')}
        tests = [r for r in truth if r['group']==group]
        if len(tests)!=len(data) or not data:
            raise ValueError('missing natural records')
        counts = Counter()
        for r in tests:
            a = data[r['locus_id']]
            if r['family']!=a['family']:
                raise ValueError('label mismatch')
            counts['multi19']+=int(a['priority'])
            counts['panel19']+=a['decision']=='COPY_REVIEW'
            for label in ('single18','one19'):
                counts[label]+=int(r[label])
        stats.append([group,len(tests),len({r['family'] for r in tests}),
                      *(counts[k] for k in ('single18','one19','multi19','panel19'))])
    write(out/'performance.tsv','group cases labels single18 one19 multi19 panel19'.split(),stats)


if __name__=='__main__':
    {'live':live,'score':score}[sys.argv[1]](*map(Path,sys.argv[2:]))
