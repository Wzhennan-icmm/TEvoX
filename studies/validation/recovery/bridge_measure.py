"""Nested MARINA flanks. Input assemblies and alpha.17 outer windows only."""
import csv
from pathlib import Path
import gzip
from itertools import groupby
import subprocess
import sys
from tempfile import TemporaryDirectory
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
from tevox_ultrashort import fasta
from tevox_relic import write

# All offsets here, as in bridge.py, are relative to the oriented 6 kb window.
REGIONS = [(1100,2750),(3410,4900),(3430,5450),(5770,9300),(6550,12300),(9000,17000)]
QUERIES = ('dm6','suzukii','eugracilis')


def path(base,t):
    for folder,suffix in [('fly','.fa'),('a9/polarity','.fa.gz'),('a15/genomes','.fa.gz')]:
        f = base/folder/(t+suffix)
        if f.is_file():
            return f
    raise ValueError('missing assembly '+t)


def fetch(f,name,start,end):
    i = 0
    found = False
    buff = []
    with (gzip.open(f,'rt') if f.suffix=='.gz' else f.open()) as fin:
        for line in fin:
            if line.startswith('>'):
                if found:
                    break
                found = line.split()[0][1:]==name
            elif found:
                q = line.strip()
                if i+len(q)>start:
                    buff.append(q[max(0,start-i):end-i])
                i+=len(q)
                if i>=end:
                    break
    if len(''.join(buff))!=end-start:
        raise ValueError('missing sequence')
    return ''.join(buff).upper()


def expand(base,root,out):
    src = base/'a17/split'
    seq = dict(fasta(src/'outer.fa'))
    with (src/'outer.tsv').open() as f:
        records = list(csv.DictReader(f,delimiter='\t'))
    write(out/'outer.tsv',list(records[0]),[r.values() for r in records])
    with (root/'ext.fa').open('w') as file:
        for r in records:
            t = r['target']
            flip = r['strand']=='-'
            s = fetch(path(base,t),r['contig'],int(r['a'])-(30000 if flip else 9000),
                      int(r['b'])+(9000 if flip else 30000))
            if flip:
                s = s.translate(str.maketrans('ACGT','TGCA'))[::-1]
            if s[9000:15000]!=seq[t]:
                raise ValueError('window orientation mismatch at '+t)
            print('>'+t,s,sep='\n',file=file)


def hits(root,out):
    # retain runs of equality, substitution and gaps, no nucleotides
    f = root/'ext.fa'
    cols = 'qseqid sseqid qstart sstart qend send length bitscore pident qseq sseq'
    cmd = ['blastn','-task','blastn','-query',f,'-subject',f,'-word_size','7',
           '-dust','yes','-reward','1','-penalty','-1','-gapopen','3','-gapextend','2',
           '-evalue','1e-8','-max_hsps','30','-max_target_seqs','30','-outfmt','6 '+cols]
    with gzip.open(out/'align.tsv.gz','wt') as dest:
        print('query\tsubject\tq_start\tt_start\tq_end\tt_end\tspan\tbits\tidentity\toperations',file=dest)
        for line in subprocess.check_output(cmd,text=True).splitlines():
            q,t,l,r,u,v,n,bits,pct,a,b = line.split()
            if q==t or int(r)>int(v) or int(n)<100 or float(pct)<65:
                continue
            i,j = int(l)-9001,int(r)-9001
            x,y = int(u)-9000,int(v)-9000
            if max(i,j)>8100 or min(x,y)<1200:
                continue
            ops = ['D' if z=='-' else 'I' if w=='-' else '=' if w==z and w in 'ACGT' else 'X'
                   for w,z in zip(a,b)]
            cigar = ''.join(str(len(list(g)))+c for c,g in groupby(ops))
            print(q,t,i,j,x,y,n,bits,pct,cigar,sep='\t',file=dest)


def genome(base,root,out):
    seq = dict(fasta(root/'ext.fa'))
    with (root/'q.fa').open('w') as dest:
        for k in QUERIES:
            for a,z in REGIONS:
                print('>'+k+'_'+str(a),seq[k][9000+a:9000+z],file=dest,sep='\n')
    with (out/'global.tsv').open('w') as dest:
        for t in ('biarmipes','suzukii','takahashii','eugracilis','ficusphila','kikkawai',
                  'rhopaloa','elegans2','droAna2','dm6','droSim1','droSec1','droYak2','droEre1'):
            cmd = ['minimap2','-x','asm20','-k11','-w5','-m30','-n3','-t1','-N10','-c',
                   '--eqx',path(base,t),root/'q.fa']
            result = subprocess.run(cmd,text=True,capture_output=True,check=True)
            for row in result.stdout.splitlines():
                print(t,*row.split()[:12],sep='\t',file=dest)


if __name__=='__main__':
    base,out = map(Path,sys.argv[1:])
    out.mkdir()
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        expand(base,root,out)
        hits(root,out)
        genome(base,root,out)
