"""Remap archived Pao probes and flanks from the observed reference coordinates."""
from family_scan import genomes, GCF, GCA, Path, sys, fasta_records, subprocess, read, write, defaultdict
from family_halves import FIELDS
from outer_score import classify
from testsites_score import project
from hashlib import sha256

SAMPLES=[GCF['yakuba'],GCA['yakuba'],'droYak2','santomea',GCF['erecta'],'orena','teissieri']
SIDES='query contig start end orientation kind missing digest'.split()
L=5000


def live(base,d):
    source=base/'a21/TEvoX-validation/outer'
    paths={g:p for g,_,p in genomes(base)}
    probes=(base/'a21/outer/queries.fa').read_text()
    queries=[]
    claims=[]
    for i,r in enumerate(read(source/'long.tsv')):
        if r['decision'] in ('LONG_LIKE','SHORT_LIKE'):
            name='F0014' if r['decision']=='LONG_LIKE' else 'P%02d'%i
            claims.append((name,r['contig'],int(r['start']),int(r['end']),r['strand'],r['decision']))
    for chrom,sequence in fasta_records(paths[GCF['yakuba']]):
        for name,c,a,b,z,kind in claims:
            if c!=chrom:continue
            for arm,x,y in [('L',a-L,a),('R',b,b+L)]:
                s=sequence[x:y].decode()
                if len(s)!=L:raise ValueError('clipped reference')
                probes+='>'+name+arm+'\n'+s+'\n'
                queries.append([name+arm,c,x,y,z,kind,L-sum(t in 'ACGT' for t in s),sha256(s.encode()).hexdigest()])
    write(d/'sources.tsv',SIDES,queries)
    align=[]
    for name in SAMPLES:
        cmd=['minimap2','-x','asm20','-t','1','-k','13','-w','7','-m','80','-s','80','-c',
             '--eqx','-N','2000','-p','0.05',paths[name],'-']
        obs=[]
        for line in subprocess.check_output(cmd,input=probes,text=True,stderr=subprocess.DEVNULL).splitlines():
            f=line.split('\t')
            r=dict(zip(FIELDS,[*f[:12],next(t[5:] for t in f[12:] if t.startswith('cg:Z:'))]))
            if r['query'] in ('full','short'):
                if int(r['qstart'])>576 or int(r['qend'])<776:continue
                if not classify(r):continue
            elif int(r['span'])<500:continue
            obs.append(r)
        print(name,len(obs),flush=True)
        pending=defaultdict(list)
        for i,r in enumerate(obs):
            if r['query'] in ('full','short'):
                verdict=classify(r)
                if verdict[-1]=='UNRESOLVED':continue
                pos=verdict[-3]
                lo,hi=pos-12,pos+12
                if r['query']=='full':
                    if r['strand']=='+':hi+=214
                    else:lo-=214
                pending[r['contig']].append((i,lo,hi))
        if pending:
            for c,seq in fasta_records(paths[name]):
                for i,a,b in pending.pop(c,[]):
                    s=seq[a:b]
                    if len(s)!=b-a:raise ValueError('clipped center')
                    obs[i]['missing']=sum(x not in b'ACGT' for x in s)
                    obs[i]['center_sha']=sha256(s).hexdigest()
                if not pending:break
            if pending:raise ValueError('missing locus')
        for r in obs:
            align.append([name,*(r[key] for key in FIELDS),r.get('missing','.'),r.get('center_sha','.')])
        write(d/'maps.tsv.gz',['target',*FIELDS,'missing','center_sha'],align)


if __name__=='__main__':
    live(*map(Path,sys.argv[1:]))
