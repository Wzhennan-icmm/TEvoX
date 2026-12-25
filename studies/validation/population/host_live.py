"""Collect whole-genome placements for separated fly host segments."""
from pathlib import Path
from collections import defaultdict
import hashlib
import subprocess
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'longreads'))
from orth_map import GCF,read,write,rc,FIELDS,fasta_records,TARGETS

IDS=('F0019','F0022','F0023','F0024')
WIDTH=8000
TARGET=TARGETS[:12]
SEGMENTS={'A':(0,1000),'B':(1000,3000),'C':(3000,WIDTH),'W':(0,WIDTH)}


def find_targets(assembly,path,queries):
    cmd=['minimap2','-t','1','-x','asm20','-c','--eqx','-k','11','-w','5','-N','40',
         '-m','40','-s','40','-p','0.3','-A','2','-B','3','-O','5,25','-E','2,1',
         '-z','400,200',path,'-']
    buf=''.join('>'+k+'\n'+q+'\n' for k,q in queries.items())
    data=subprocess.check_output(cmd,input=buf,text=True,stderr=subprocess.DEVNULL)
    print(assembly,len(queries),len(data.splitlines()),flush=True)
    for line in data.splitlines():
        row=line.split('\t')
        if int(row[10])<250:continue
        yield [assembly,*row[:12],next(v[5:] for v in row[12:] if v.startswith('cg:Z:'))]


def tiled(label,left,right):
    if len(left)!=WIDTH or len(right)!=WIDTH:
        raise ValueError('missing host arm')
    for tag,(a,b) in SEGMENTS.items():
        yield label+'L'+tag,left[WIDTH-b:WIDTH-a]
        yield label+'R'+tag,right[a:b]


def reference(b,src):
    return {r['assembly']:r for r in read(src/'references.tsv') if r['assembly'] in TARGET}


def forward(b,d):
    prev=b/'a22/TEvoX-validation/orth'
    refs=reference(b,prev)
    for row in refs.values():
        h=hashlib.sha256()
        with (b/row['path']).open('rb') as fp:
            for part in iter(lambda:fp.read(1024**2),b''):h.update(part)
        if h.hexdigest()!=row['sha256']:raise ValueError('inconsistent reference')
    write(d/'references.tsv',list(refs[GCF]),(r.values() for r in refs.values()))
    sites={r['locus_id']:r for r in read(prev/'family_sites.tsv') if r['locus_id'] in IDS}
    queries={}
    measurements=[]
    for c,seq in fasta_records(b/refs[GCF]['path']):
        for k,r in sorted(sites.items()):
            if c!=r['contig']:continue
            a,e=int(r['first']),int(r['second'])
            host=seq[a-WIDTH:e+WIDTH].decode()
            if not set(host)<=set('ACGT'):raise ValueError('unexpected ambiguity')
            if host[WIDTH-1:WIDTH+1]!=host[-WIDTH-1:-WIDTH+1]:raise ValueError('unmatched duplication')
            l,u=host[:WIDTH],host[-WIDTH:]
            queries.update(tiled(k,l,u))
            queries[k+'N']=host
            queries[k+'J']=l+u
            # Equivalent placements of the same deletion, including the TSD.
            pre=post=0
            while a-pre>0 and seq[a-pre-1]==seq[e-pre-1]:pre+=1
            while e+post<len(seq) and seq[a+post]==seq[e+post]:post+=1
            measurements.append([k,c,a,e,pre,post,hashlib.sha256(host.encode()).hexdigest()])
    if len(measurements)!=len(IDS):raise ValueError('missing candidate')
    write(d/'sites.tsv','id contig left right shift_left shift_right sha256'.split(),measurements)
    write(d/'maps.tsv.gz',['assembly',*FIELDS],
          (row for t in TARGET for row in find_targets(t,b/refs[t]['path'],queries)))


def reverse(b,d):
    refs=reference(b,d)
    records=[]
    probes={}
    for asm in TARGET:
        todo=defaultdict(list)
        for r in read(d/'junctions.tsv'):
            if r['assembly']==asm and r['contig']!='.':
                todo[r['contig']].append(r)
        if not todo:continue
        for c,s in fasta_records(b/refs[asm]['path']):
            for r in todo.pop(c,[]):
                a,e=int(r['start']),int(r['end'])
                if a<WIDTH or e+WIDTH>len(s):continue
                h=s[a-WIDTH:e+WIDTH].decode()
                if r['strand']=='-':h=rc(h)
                probes.update(tiled(asm+'_'+r['id'],h[:WIDTH],h[-WIDTH:]))
                def ambiguous(x):
                    return sum(b not in 'ACGT' for b in x)
                records.append([asm,r['id'],ambiguous(h[:WIDTH]),ambiguous(h[-WIDTH:]),
                    ambiguous(h[WIDTH-48:-WIDTH+48]),hashlib.sha256(h.encode()).hexdigest()])
        if todo:raise ValueError('unseen target contig')
    write(d/'windows.tsv','assembly id left_N right_N center_N sha256'.split(),records)
    write(d/'reverse.tsv.gz',['assembly',*FIELDS],find_targets(GCF,b/refs[GCF]['path'],probes))


if __name__=='__main__':
    {'forward':forward,'reverse':reverse}[sys.argv[1]](*map(Path,sys.argv[2:]))
