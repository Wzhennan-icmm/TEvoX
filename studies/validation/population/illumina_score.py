"""Conditional likelihood-free comparison of native and excised Illumina junctions."""
from collections import defaultdict
from pathlib import Path
import gzip
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'pangraph'))
from copies_measure import read,write,rc,fasta_records

MEASURE='id spot mate strand state offset left_words right_words mismatches other_mismatches core_errors'.split()
MODES=('left','right','short')
W=240


def load_contexts(d,reference):
    targets=list(read(d/'targets.tsv'))
    words=defaultdict(set)
    for x in read(d/'markers.tsv'):
        if x['copies']=='1':
            words[x['id']].add(int(x['pos']))
    surfaces={}
    index={}
    for name,seq in fasta_records(reference):
        for t in targets:
            if t['contig']!=name:continue
            k=t['id']
            a,b=int(t['start']),int(t['end'])
            left=seq[a-W:a].decode()
            right=seq[b:b+W].decode()
            body=seq[a:b].decode()
            if len(body)<151:raise ValueError('unexpected target length')
            surfaces[k]={'left':left+body,'right':body[-151:].rjust(W,'N')+right,'short':left+right}
            for p in words[k]:
                token=seq[p:p+21].decode()
                if token in index or rc(token) in index:
                    raise ValueError('nonunique token')
                index[token]=(k,'left' if p<a else 'right',p-a if p<a else p-b)
    if len(surfaces)!=len(targets):raise ValueError('missing target contigs')
    return surfaces,index


def project(code,mate,seq,index,surfaces):
    for direction,readseq in [('+',seq),('-',rc(seq))]:
        anchors=defaultdict(set)
        for i in range(len(readseq)-20):
            hit=index.get(readseq[i:i+21])
            if not hit:continue
            k,side,pos=hit
            off=pos-i
            if not -126<=off<=-25:continue
            anchors[k,off,side].add(i)
        for k,off,side in list(anchors):
            checks={}
            for state in (side,'short'):
                ref=surfaces[k][state][off+W:off+W+151]
                if len(ref)!=len(readseq):raise ValueError('invalid context')
                mis=[i for i,(x,y) in enumerate(zip(readseq,ref)) if x!=y or x not in 'ACGT']
                checks[state]=(len(mis),sum(-12<=i+off<12 for i in mis))
            # Keep all anchors in the measurement table. Collapse symmetric short
            # comparisons conservatively using the better long competitor.
            for state,other in ((side,'short'),('short',side)):
                a,b=checks[state]
                yield [k,code,mate,direction,state,off,len(anchors[k,off,'left']),
                       len(anchors[k,off,'right']),a,checks[other][0],b]


def measure(d,reference,fragments):
    surfaces,index=load_contexts(d,reference)
    # Probe the exact synthetic 151-bp windows of both states. This
    # detects lack of usable host markers or an insufficient score margin.
    control=[]
    for k,models in sorted(surfaces.items()):
        for state,seq in sorted(models.items()):
            n=0
            for off in range(25,127):
                obs=project('control',1,seq[W-off:W-off+151],index,surfaces)
                accepted=[x for x in obs if x[0]==k and x[4]==state and x[5]==-off
                          and x[8]==0 and (state=='right' or x[6]) and (state=='left' or x[7])]
                if accepted and min(x[9] for x in accepted)>=5:n+=1
            control.append([k,state,102,n])
    write(d/'callable.tsv','id state placements callable'.split(),control)
    counts,=read(d/'counts.tsv')
    results={}
    ids=set()
    with gzip.open(fragments,'rt') as f:
        for line in f:
            code,seq=line.strip().split('\t')
            if code in ids or len(seq)!=302 or not 1<=int(code)<=int(counts['spots']):
                raise ValueError('invalid fragment')
            ids.add(code)
            for j,s in enumerate((seq[:151],seq[151:]),1):
                for r in project(code,j,s,index,surfaces):
                    key=tuple(r[:6])
                    if key not in results or r[9]<results[key][9]:results[key]=r
    if len(ids)!=int(counts['selected']):raise ValueError('incomplete selection')
    write(d/'measurements.tsv.gz',MEASURE,sorted(results.values()))
    # Descriptive, post-hoc host mismatch diagnostic. Use labels only
    # within a locus and position, never as bases across loci.
    seen={}
    with gzip.open(fragments,'rt') as f:
        for line in f:
            code,seq=line.strip().split('\t')
            seen[code]=seq
    offsets={'F0023':-63,'F0024':-18}
    labels=defaultdict(dict)
    rows=[]
    for r in sorted(results.values()):
        k,code,mate,direction,state,off=r[:6]
        if k not in offsets or state=='right' or off>offsets[k]:continue
        q=seen[code][(mate-1)*151:mate*151]
        v=(rc(q) if direction=='-' else q)[offsets[k]-off]
        own=surfaces[k][state][W+offsets[k]]
        label='.' if v not in 'ACGT' else 'REF' if v==own else labels[k].setdefault(v,'ALT'+str(len(labels[k])+1))
        rows.append([*r[:6],offsets[k],label])
    write(d/'host.tsv',MEASURE[:6]+['site','label'],rows)


def calls(src,d):
    d.mkdir(exist_ok=True)
    counts,=read(src/'counts.tsv')
    if counts['run']!='SRR12340897' or int(counts['spots'])!=29514572 or int(counts['bases'])!=8913400744:
        raise ValueError('bad study size')
    targets={r['id'] for r in read(src/'targets.tsv')}
    candidates=defaultdict(list)
    for r in read(src/'measurements.tsv.gz'):
        k,state=r['id'],r['state']
        if k not in targets or state not in MODES or not -126<=int(r['offset'])<=-25:
            raise ValueError('invalid measurement')
        if int(r['mismatches'])>3 or int(r['other_mismatches'])-int(r['mismatches'])<5:continue
        if state in ('left','short') and not int(r['left_words']):continue
        if state in ('right','short') and not int(r['right_words']):continue
        candidates[r['spot']].append(r)
    by=defaultdict(list)
    for group in candidates.values():
        if len({(r['id'],r['state']=='short') for r in group})!=1:continue
        for state in {r['state'] for r in group}:
            rows=[r for r in group if r['state']==state]
            if len({r['mate'] for r in rows})<len(rows):continue
            best=min(rows,key=lambda x:(int(x['mismatches']),int(x['core_errors']),x['mate']))
            by[best['id'],state].append(best)
    detail=[]
    summary=[]
    for k in sorted(targets):
        for state in MODES:
            rows=by[k,state]
            kept={}
            for r in sorted(rows,key=lambda x:(int(x['mismatches']),int(x['core_errors']),int(x['spot']))):
                kept.setdefault(int(r['offset']),r)
            plus=sum(r['strand']=='+' for r in kept.values())
            exact=sum(int(r['mismatches'])==0 for r in kept.values())
            core=sum(int(r['core_errors'])==0 for r in kept.values())
            status=('SUPPORTED' if len(kept)>=3 and 0<plus<len(kept)
                    else 'LIMITED' if kept else 'UNRESOLVED')
            summary.append([k,state,len(rows),len(kept),plus,len(kept)-plus,exact,core,status])
            detail.extend([r[c] for c in MEASURE] for r in kept.values())
    write(d/'junctions.tsv','id state fragments starts plus minus exact exact24 status'.split(),summary)
    write(d/'kept.tsv',MEASURE,detail)
    if (src/'host.tsv').exists():
        ids={tuple(r[:6]) for r in detail}
        write(d/'host_kept.tsv',MEASURE[:6]+['site','label'],
              ([x[c] for c in MEASURE[:6]+['site','label']] for x in read(src/'host.tsv')
               if tuple(x[c] for c in MEASURE[:6]) in ids))
    print((d/'junctions.tsv').read_text())


if __name__=='__main__':
    {'measure':measure,'calls':calls}[sys.argv[1]](*map(Path,sys.argv[2:]))
