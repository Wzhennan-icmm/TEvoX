"""Reconstruct separate consensus profiles using one copy per eligible background."""
from family_context import contexts,sha
from family_scan import Counter,defaultdict,Path,sys,read,write,re,genomes,TemporaryDirectory,blast,FIELDS,GCF
from family_group import decode
from itertools import groupby

PROFILE='id species component insertion_bp deletion_bp symbols'.split()


def panel(d):
    loci={r['id']:r for r in read(d/'candidates.tsv')}
    members=defaultdict(list)
    for r in read(d/'review.tsv'):
        if r['status']=='REVIEW' or (r['status']=='NO_GENE_MAP' and r['species']=='santomea'):
            members[r['component']].append(r)
    return [min(group,key=lambda h:(h['assembly']!=GCF['yakuba'],-int(loci[h['id']]['matches']),h['id']))
            for key,group in sorted(members.items())]


def alignment(b,d):
    hsps={i:decode(r) for i,r in enumerate(read(d/'hsps.tsv.gz'),1)}
    chosen={r['id']:r for r in panel(d)}
    by_key={r['id']:s for r,l,s,h in contexts(b,d) if r['id'] in chosen}
    rows={}
    for r in read(d/'candidates.tsv'):
        k=r['id']
        if k not in chosen:continue
        h=hsps[int(r['hsp'])]
        if h['qstart'] or h['qend']!=212:raise ValueError('incomplete alignment')
        s=by_key[k]
        i=0
        out=''
        for n,op in re.findall(r'(\d+)([=XDI])',h['geometry']):
            n=int(n)
            if op=='I':
                out+='-'*n
            else:
                if op!='D':out+=s[i:i+n]
                i+=n
        if i!=len(s) or len(out)!=212:raise ValueError('inconsistent CIGAR')
        rows[k]=out
    return rows


def mode(seq):
    if len(seq)<3:raise ValueError('inadequate profile panel')
    output=''
    for col in zip(*seq):
        top,n=Counter(col).most_common(1)[0]
        output+=top if 4*n>=3*len(col) else '?'
    return output


def consensus(rows,groups,k):
    return mode([seq for name,seq in rows.items() if name in groups[k]])


def measure(b,d):
    aln=alignment(b,d)
    meta={r['id']:r for r in panel(d)}
    groups=defaultdict(set)
    for name,r in meta.items():groups[r['species']].add(name)
    masks=['' for _ in aln]
    for col in zip(*aln.values()):
        symbols={}
        for i,x in enumerate(col):
            masks[i]+='-' if x=='-' else symbols.setdefault(x,str(len(symbols)))
    data=[]
    for (name,s),mask in zip(aln.items(),masks):
        r=meta[name]
        data.append([name,r['species'],r['component'],int(r['length'])-(212-s.count('-')),s.count('-'),mask])
    write(d/'symbols.tsv',PROFILE,data)
    probe=consensus(aln,groups,'santomea').replace('-','').replace('?','N')
    write(d/'profile_sha.tsv',['species','length','unresolved','sha256'],
          [['santomea',len(probe),probe.count('N'),sha(probe)]])
    print('probe',len(probe),probe.count('N'),flush=True)
    test=[]
    with TemporaryDirectory(dir=d.parent) as tmp:
        q=Path(tmp)/'profile.fa'
        q.write_text('>profile\n'+probe+'\n')
        for name,sp,path in genomes(b):
            if sp not in {'erecta','santomea','teissieri','orena'} and name!=GCF['yakuba']:continue
            rows=list(blast(q,path))
            print(name,len(rows),max((r[2]-r[1] for r in rows),default=0),flush=True)
            test.extend([[name,*r] for r in rows])
    write(d/'sensitivity.tsv.gz',FIELDS,test)


if __name__=='__main__':
    measure(*map(Path,sys.argv[1:]))
