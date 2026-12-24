"""Recheck the boundary-adjusted interiors against raw and quarantined references."""
from pathlib import Path
import subprocess
import sys
import gzip
from concurrent.futures import ThreadPoolExecutor
from copies_seeds import scan, EVIDENCE, reduce
from tempfile import TemporaryDirectory
from collections import defaultdict
from copies_measure import fasta,read,write,rc

FIELDS='set query reference blocked start end subject_start subject_end identities columns evalue score'.split()


def live(base,d):
    d.mkdir()
    ext={r['key']:int(r['group_extension']) for r in read(base/'a21/cross/bundle/target_pair/extensions.tsv')}
    strands={r['sample']:r['strand'] for r in read(base/'a21/seeds/bundle/nested.tsv')}
    veto=set((base/'a20/clean/exclude.txt').read_text().splitlines())
    seqs=[]
    rows=[]
    with TemporaryDirectory() as tmp:
        q=Path(tmp)/'cores.fa'
        with q.open('w') as f:
            for k,s in fasta(base/'a21/seeds/contexts.fa'):
                if k not in strands:continue
                b=120-ext[k]
                x=s[b:-b]
                if strands[k]=='-':x=rc(x)
                core=x[2:-2]
                seqs.append((k,x,core))
                print('>'+k,core,sep='\n',file=f)
        if len(seqs)!=15:raise ValueError('incomplete set')
        probes=Path(tmp)/'cores.txt'
        with probes.open('w') as f:
            for k,x,t in seqs:
                print(k,t,file=f)
        with ThreadPoolExecutor(max_workers=2) as ex:
            left,right=ex.map(lambda sp:scan(base,probes,base/'a21/copies/scan',sp),['yakuba','erecta'])
        null=['.']*5
        write(d/'seed_evidence.tsv.gz',EVIDENCE,
              ([k,len(t),*left.get(k,null),*right.get(k,null)] for k,x,t in seqs))
        sites=defaultdict(list)
        for row in read(base/'a21/outer/bundle/sites.tsv'):
            sites[row['contig']].append((row['key'],int(row['start'])+2,int(row['end'])-2))
        overlaps=[]
        with gzip.open(next((base/'a9/genomes').glob('GCF_016746365.2*gff.gz')),'rt') as annotations:
            for line in annotations:
                if line.startswith('#'):continue
                c,_,label,a,b,*_=line.split('\t')
                if label in {'CDS','exon','pseudogene'}:
                    for k,x,y in sites.get(c,[]):
                        if x<int(b) and int(a)-1<y:overlaps.append((k,c,label,int(a)-1,int(b)))
        write(d/'overlaps.tsv','query contig type start end'.split(),overlaps)
        for kind,lib in [('raw','a15/mosaic/raw3/library.fa'),('clean','a20/clean/library.fa')]:
            cmd=['blastn','-query',q,'-subject',base/lib,'-task','blastn','-dust','no','-word_size','8',
                 '-evalue','0.001','-max_target_seqs','10000','-outfmt',
                 '6 qseqid sseqid qstart qend sstart send nident length evalue bitscore']
            for line in subprocess.check_output(cmd,text=True).splitlines():
                k,ref,*fields=line.split()
                rows.append([kind,k,ref,int(ref in veto),*fields])
    write(d/'hits.tsv',FIELDS,rows)
    pairs=sorted({x[:2] for _,x,_ in seqs})
    meta=[]
    for k,x,t in seqs:
        inv=sum(a==b for a,b in zip(t[:10],rc(t[-10:])))
        meta.append([k,len(t),pairs.index(x[:2]),int(x[:2]==x[-2:]),inv])
    write(d/'core.tsv','query length word_class duplicate inverted10'.split(),meta)
    replay(d,d)


def replay(src,d):
    q={r['query']:r for r in read(src/'core.tsv')}
    reduce(src,d,len(q))
    if set(q)!={r['locus_id'] for r in read(d/'seed_hosts.tsv.gz')}:raise ValueError('wrong host panel')
    tx={r['locus_id'] for r in read(d/'seed_hosts.tsv.gz') if r['host']=='1'}
    overlaps={r['query'] for r in read(src/'overlaps.tsv')}
    if not overlaps<=q.keys():raise ValueError('unexpected exon overlap')
    print('Gene overlaps',len(overlaps))
    groups=defaultdict(list)
    for r in read(src/'hits.tsv'):
        if r['query'] not in q:raise ValueError('unknown fragment')
        groups[r['set'],r['reference'],r['blocked']].append(r)
    result=[]
    for key,rs in sorted(groups.items()):
        present={r['query'] for r in rs}
        covered={r['query'] for r in rs if 5*(int(r['end'])-int(r['start'])+1)>=4*int(q[r['query']]['length'])}
        result.append([*key,len(present),len(covered),max(float(r['score']) for r in rs)])
    write(d/'summary.tsv','set reference blocked queries covered80 max_score'.split(),result)
    blocked={r['query'] for r in read(src/'hits.tsv') if r['blocked']=='1'}
    rows=[]
    for k,r in sorted(q.items()):
        bad=[int(k in s) for s in (tx,overlaps,blocked)]
        state='REMOVE' if any(bad) else 'REFERENCE_ASSOCIATED'
        rows.append([k,r['length'],r['inverted10'],r['duplicate'],*bad,state])
    write(d/'review.tsv','key size inverted10 duplicate transcript gene excluded status'.split(),rows)
    print('Extended interiors',len(q),'entries',len(result),'veto matches',sum(r[2]=='1' for r in result))


if __name__=='__main__':
    {'live':live,'replay':replay}[sys.argv[1]](*map(Path,sys.argv[2:]))
