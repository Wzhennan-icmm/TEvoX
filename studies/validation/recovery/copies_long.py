"""Project held-out short intervals from their two flanks before retrieving centers."""
from collections import defaultdict,Counter
from pathlib import Path
import sys,subprocess
from copies import (table,write,TARGETS,LOCI,reverse,masks,outside,fasta_records,
                    contexts,project,score,evidence,FIELDS)
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'breakpoint'))
from dispersal import Annotations
from tevox_ultrashort import profiles,fasta

AXES='yakuba erecta'.split()
PROBES='locus_id template axis left right length status'.split()
HITS='locus_id axis side target contig strand position span matches score'.split()


def probes(base):
    with (base/'a13/renew/full.fa').open() as f:
        long={h[1:].strip():next(f).strip()[1000:-1000] for h in f}
    data=defaultdict(dict)
    refs={}
    for r in table(base/'a16/trim/alleles.tsv'):
        k='L'+r['locus_id']
        h=long[r['locus_id']+'.'+r['sample']]
        i=(len(h)-len(r['body']))//2
        if h[i:i+len(r['body'])]!=r['body']:
            raise ValueError('trim context mismatch')
        data[k][r['sample']]=(h[max(0,i-98):i],r['body'],h[i+len(r['body']):i+len(r['body'])+98])
        refs[k]='carrier'
    lookup=defaultdict(dict)
    for r in table(base/'a17/genome/alleles.tsv'):
        if r['locus_id'] in LOCI:
            lookup[r['locus_id']][r['sample']]=(r['group'],r['left'],r['body'],r['right'])
    lib=dict(fasta(base/'a15/mosaic/raw3/library.fa'))
    for r in table(base/'a18/period/bundle/genome/features.tsv'):
        if r['locus_id'] not in lookup:
            continue
        k='L'+r['locus_id']
        h=lib[r['reference']]
        x,y=int(r['rs']),int(r['re'])
        if r['strand']=='-':
            h,x,y=reverse(h),len(h)-y,len(h)-x
        refs[k]=r['reference']
        cols,_=profiles(lookup[r['locus_id']],False)
        for g in AXES:
            center=''.join(c.get(g,'-') for c in cols[int(r['qs']):int(r['qe'])])
            data[k][g]=(h[max(0,x-98):x],center,h[y:y+98])
    meta,fa=[],[]
    for k,samples in sorted(data.items()):
        ready=all(min(len(l),len(r))>=36 and set(l+r)<=set('ACGT') for l,body,r in samples.values())
        for axis in AXES:
            l,body,r=samples[axis]
            meta.append((k,refs[k],axis,len(l),len(r),len(body),'READY' if ready else 'SHORT_ARM'))
            if ready and (refs[k]=='carrier' or axis=='yakuba'):
                fa.extend(['>'+k+'.'+axis+'.left',l,'>'+k+'.'+axis+'.right',r])
    return data,meta,'\n'.join(fa)+'\n'


def blast(source,panel,target,metadata):
    lengths={(k,g):a for k,ref,g,a,b,n,status in metadata}
    args=['blastn','-subject',str(source),'-task','blastn','-word_size','11','-dust','yes',
          '-max_target_seqs','50000','-evalue','0.01','-outfmt',
          '6 qseqid sseqid qstart qend sstart send nident pident bitscore']
    results=subprocess.check_output(args,input=panel,text=True)
    for line in results.splitlines():
        name,c,x,y,a,b,n,p,score=line.split()
        k,g,side=name.split('.')
        x,y,a,b,n=map(int,(x,y,a,b,n))
        overhang=lengths[k,g]-y if side=='left' else x-1
        if overhang>5 or n<34 or float(p)<72 or y-x+1<36:
            continue
        if a<b:
            pos,z=(b+overhang if side=='left' else a-1-overhang),'+'
        else:
            pos,z=(b-1-overhang if side=='left' else a+overhang),'-'
        yield k,g,side,target,c,z,pos,y-x+1,n,score


def search(base,bundle):
    data,meta,fa=probes(base)
    write(bundle/'probes.tsv',PROBES,meta)
    hits=[]
    for t in TARGETS:
        hits.extend(blast(base/'fly'/(t+'.fa'),fa,t,meta))
        print(t,len(hits),flush=True)
    write(bundle/'hits.tsv.gz',HITS,hits)


if __name__=='__main__' and sys.argv[1]=='search':
    search(*map(Path,sys.argv[2:]))


def positions(folder):
    info={r['locus_id']:(r['template'],int(r['length'])) for r in table(folder/'probes.tsv')}
    lookup=defaultdict(lambda:defaultdict(lambda:defaultdict(set)))
    for r in table(folder/'hits.tsv.gz'):
        key=(r['locus_id'],r['target'],r['contig'],r['strand'])
        lookup[key][r['axis']][r['side']].add(int(r['position']))
    results=[]
    for (k,t,c,z),samples in sorted(lookup.items()):
        ref,size=info[k]
        calls={}
        for g in AXES:
            pairs=set()
            for x in samples[g]['left']:
                for y in samples[g]['right']:
                    n=(y-x) if z=='+' else (x-y)
                    if 2*size>=n>=max(size//2,12):
                        pairs.add(tuple(sorted((x,y))))
            calls[g]=pairs
        # Permit only mutually consistent placements from both carrier anchors.
        a,b=(calls[g] for g in AXES)
        if ref=='carrier':
            edges=[(x,y) for x in a for y in b if max(abs(x[i]-y[i]) for i in (0,1))<=3]
            da,db=Counter(x for x,y in edges),Counter(y for x,y in edges)
            for x,y in edges:
                if da[x]==db[y]==1:
                    results.append((k,t,c,z,*x,*y))
        else:
            results.extend((k,t,c,z,*x,'.','.') for x in a)
    return sorted(results)


def derived(folder,out):
    pairs=positions(folder)
    write(out/'locations.tsv.gz','locus_id target contig strand start end e_start e_end'.split(),pairs)
    return pairs


def retrieve(base,pairs):
    targets=defaultdict(lambda:defaultdict(list))
    for k,t,c,z,a,b,_,_ in pairs:
        targets[t][c].append((k,z,a,b))
    for t in TARGETS:
        path=base/'fly'/(t+'.bed')
        ann,bed=Annotations(path),masks(path)
        for c,seq in fasta_records(base/'fly'/(t+'.fa')):
            for k,z,a,b in targets[t].pop(c,[]):
                if a<250 or b>len(seq)-250:
                    continue
                x,y=outside(bed,c,a,b)
                left,right=contexts(seq,x,y,z)
                body=seq[a:b].decode()
                if set(body)-set('ACGT'):
                    continue
                # Family assignment requires the center and at least
                # 30 bases of surrounding context on each side.
                label=ann.label(c,a-30,b+30,z)
                if label!=ann.label(c,a,b,z) and label!='VETO':
                    label='PARTIAL'
                yield k,t,c,a,b,z,label,left,right,body if z=='+' else reverse(body)
        if targets[t]:
            raise ValueError('missing target')


def finish(base,root):
    bundle=root/'bundle/long'
    data,_,_=probes(base)
    pairs=derived(bundle,bundle)
    seqs=evidence(list(retrieve(base,pairs)),bundle)
    assignments=score(bundle,bundle)
    rows=[]
    for k in sorted(data):
        a,b=[data[k][g][1] for g in AXES]
        pivot=''.join(x if x in 'ACGT' else y for x,y in zip(a,b))
        if len(a)!=len(b) or set(pivot)-set('ACGT'):
            raise ValueError('unalignable queries at '+k)
        rows.extend([[k,g,g,'.','query',data[k][g][1]] for g in AXES])
        for j,u,g,f in assignments:
            if j==k:
                rows.append([k,u,g,f,'copy',project(pivot,seqs[u])])
    write(root/'long.tsv.gz',FIELDS,rows)


if __name__=='__main__' and sys.argv[1]!='search':
    {'finish':finish,'replay':derived}[sys.argv[1]](*map(Path,sys.argv[2:]))
