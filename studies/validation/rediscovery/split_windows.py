"""Follow-up of the reciprocally nominated MARINA island using outer alignments."""
from pathlib import Path
import sys
import gzip
import tarfile
from split_follow import Y,E,TARGETS,FOCUS,FLANK,genome,records,rc,fasta_records,write
from random import Random

def annotations(scratch,d):
    raw=scratch/'fly/raw'
    records=[]
    with tarfile.open(raw/'droYak2.chromOut.tar.gz') as f:
        for line in f.extractfile('3L/chr3L.fa.out'):
            r=line.decode().split()
            if len(r)>14 and r[9]==FOCUS and 18646030<=int(r[5])<=18646514:
                records.append((Y,r[4],int(r[5])-1,r[6],r[8],r[9],r[11],r[12],r[0]))
    with gzip.open(raw/'droEre1.rmsk.txt.gz','rt') as f:
        for line in f:
            r=line.split()
            if r[5]=='scaffold_4784' and r[10]==FOCUS and 18330587<=int(r[6])<=18331065:
                records.append((E,r[5],r[6],r[7],r[9],r[10],r[13],r[14],r[1]))
    if len(records)!=4:
        raise ValueError('unexpected annotation coordinates')
    write(d/'consensus.tsv','query contig a b strand label consensus_first consensus_last score',records)

def run(scratch,d):
    annotations(scratch,d)
    rng=Random(437572)
    with (d/'control.fa').open('w') as f:
        for k,s in fasta_records(d/'bodies.fa'):
            if k.startswith(FOCUS+'.'):
                print('>'+k,s.decode(),sep='\n',file=f)
                for j in range(50):
                    rng.shuffle(s)
                    print(f'>{k}.shuffle{j}',s.decode(),sep='\n',file=f)
    with (d/'win.fa').open('w') as f:
        for k,s in fasta_records(d/'full.fa'):
            if k.startswith(FOCUS+'.') and k.endswith('.F'):
                print('>'+k,s.decode(),sep='\n',file=f)
    windows=[]
    with (d/'outer.fa').open('w') as f:
        for g in TARGETS:
            hits=[]
            for row in records(d/(g+'.paf.gz')):
                if not row[0].startswith(FOCUS+'.') or 'tp:A:P' not in row or int(row[11])<40:continue
                a,b=map(int,row[2:4])
                if b<1000 or a>300:continue
                direction=row[4]
                center=int(row[7])+FLANK-a if direction=='+' else int(row[8])-FLANK+a
                hits.append((row[5],direction,center))
            if not hits or len({v[:2] for v in hits})!=1:continue
            c,strand,cx=sorted(hits)[len(hits)//2]
            for chrom,seq in fasta_records(genome(scratch,g)):
                if chrom!=c:continue
                a,b=max(0,cx-3000),min(len(seq),cx+3000)
                dna=seq[a:b].decode()
                windows.append((g,c,a,b,strand,cx,len(hits),dna.count('N')))
                print('>'+g,rc(dna) if strand=='-' else dna,sep='\n',file=f)
                break
    write(d/'outer.tsv','target contig a b strand expected_left support Ns',windows)
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
