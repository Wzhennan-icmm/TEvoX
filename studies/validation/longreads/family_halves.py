"""Independent check on overlapping opposing-arm hits in erecta and orena."""
from family_context import genomes,read,write,Path,sys,defaultdict,sha,fasta_records,subprocess,rc,GCF
from family_scan import GCA,gzip,re,TemporaryDirectory
from testsites_live import FIELDS
from family_group import decode

META='id assembly contig start end strand primary opposite overlap_bases body_sha window_sha'.split()
HOST='id label start end name'.split()
LEN=1500


def targets(src):
    data=[decode(r) for r in read(src/'hsps.tsv.gz') if r['assembly'] in
          (GCF['erecta'],GCA['erecta'],'droEre1','orena')]
    candidates=[]
    for r in data:
        if len(r['paired'])<80:continue
        rev=max((min(r['end'],h['end'])-max(r['start'],h['start']),len(h['paired']))
                for h in data if h['contig']==r['contig'] and h['strand']!=r['strand']
                and h['assembly']==r['assembly'])
        candidates.append([r['assembly'],r['contig'],r['start'],r['end'],r['strand'],len(r['paired']),rev[1],rev[0]])
    return [['H%02d'%i,*r] for i,r in enumerate(sorted(candidates),1)]


def measure(base,d):
    table=targets(d)
    rows,meta=[],[]
    queries=[]
    paths={a:f for a,sp,f in genomes(base)}
    for label in sorted({row[1] for row in table}):
        todo={c for k,g,c,*_ in table if g==label}
        for c,raw in fasta_records(paths[label]):
            if c in todo:
                for row in table:
                    k,g,ctg,a,z,strand=row[:6]
                    if g!=label or c!=ctg:continue
                    seq=raw[a-LEN:z+LEN].decode()
                    if len(seq)!=2*LEN+z-a:raise ValueError('clipped query')
                    if strand=='-':seq=rc(seq)
                    meta.append(row+[sha(seq[LEN:-LEN]),sha(seq)])
                    for tag,p in [('L',seq[:LEN]),('R',seq[-LEN:]),('N',seq)]:
                        queries.append('>'+k+tag+'\n'+p+'\n')
                todo.remove(c)
                if not todo:break
    write(d/'fragments.tsv',META,sorted(meta))
    source=next(r for r in table if r[1]==GCF['erecta'])
    k,g,c,x,y=source[:5]
    with gzip.open(next((base/'a9/genomes').glob(g+'*gff.gz')),'rt') as f:
        host=set()
        for line in f:
            if line.startswith('#'):continue
            t,_,kind,a,z,_,_,_,tags=line.split('\t',8)
            if t!=c or kind not in ('gene','exon'):continue
            a,z=int(a)-1,int(z)
            if z>x-LEN and a<y+LEN:
                name=re.search(r'(?:^|;)gene=([^;]+)',tags.strip())
                host.add((k,kind,a,z,name[1] if name else '.'))
    write(d/'fragment_genes.tsv',HOST,sorted(host))
    for label in [GCF['erecta'],GCF['yakuba'],'orena','santomea','teissieri','dm6']:
        cmd=['minimap2','-t','1','-x','asm20','-c','--eqx','-k','11','-w','5','-N','30',
             '-m','40','-s','40','-p','0.4','-A','2','-B','3','-O','5,25','-E','2,1',
             '-z','400,200',paths[label],'-']
        for line in subprocess.check_output(cmd,input=''.join(queries),text=True,stderr=subprocess.DEVNULL).splitlines():
            f=line.split('\t')
            if int(f[10])>=250:
                rows.append([label,*f[:12],next(x[5:] for x in f[12:] if x.startswith('cg:Z:'))])
        print(label,len(rows),flush=True)
    write(d/'fragment_hits.tsv.gz',['target',*FIELDS],rows)


if __name__=='__main__':
    measure(*map(Path,sys.argv[1:]))
