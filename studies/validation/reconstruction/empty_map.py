"""Map distal arms without the alleles or proximal alignment windows."""
import csv
import gzip
from pathlib import Path
import subprocess
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
from tevox_locate import fasta_records

INNER = ('droYak2','droEre1','dm6','droSim1','droSec1')
OUTER = ('biarmipes','suzukii','takahashii','ficusphila','eugracilis','elegans','droAna2')
PLUS = ('rhopaloa','kikkawai','elegans2')
CARRIER = set(INNER[:2])
FIELDS = 'locus_id genome_id contig start end strand'.split()
FLANK = 4250
INNER_EDGE = 250
RC = bytes.maketrans(b'ACGTRYMKSWBDHVN',b'TGCAYRKMSWVHDBN')


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))


def write(path,keys,rows):
    with path.open('w') as f:
        print(*keys,file=f,sep='\t')
        for row in rows:
            print(*row,file=f,sep='\t')


def genome(g,fly,outer):
    return fly/(g+'.fa') if g in INNER or g=='droAna2' else outer/(g+'.fa.gz')


def rev(d):
    return d.translate(RC)[::-1]


def templates(root):
    records = [tuple(r[k] for k in FIELDS) for r in read(root/'indels/templates.tsv')]
    for r in read(root/'indels/all/positions.tsv'):
        if r['locus_id']=='U000885':
            records.append(tuple(r[k] for k in FIELDS))
    for r in read(root/'indels/candidates.tsv'):
        if r['locus_id']=='U000885':
            cut = (int(r['left'])+int(r['right']))//2
            records.append(('U000885',r['control'],r['chrom'],str(cut),str(cut),r['y_sense']))
    assert len({r[0] for r in records})==271
    return sorted(records)


def oriented(db,r,pad):
    a,b = int(r['start']),int(r['end'])
    dna = db[r['contig']]
    if a<pad or b+pad>len(dna):
        return b''
    raw = bytes(dna[a-pad:b+pad])
    return raw if r['strand']=='+' else rev(raw)


def run(root,fly,outer,work,minimap):
    d = work/'bundle'
    d.mkdir()
    write(d/'templates.tsv',FIELDS,templates(root))
    records = read(d/'templates.tsv')
    probe = work/'arms.fa'
    with probe.open('wb') as f:
        for g in INNER:
            db=dict(fasta_records(genome(g,fly,outer)))
            for r in records:
                if r['genome_id']!=g:
                    continue
                seq=oriented(db,r,FLANK)
                if not seq:
                    continue
                for side,arm in [('L',seq[:FLANK-INNER_EDGE]),('R',seq[-FLANK+INNER_EDGE:])]:
                    if arm.count(b'N')>len(arm)//20:
                        continue
                    f.write(('>'+r['locus_id']+'|'+g+'|'+side+'\n').encode()+arm+b'\n')
            del db
    scan(root,fly,outer,work,minimap,OUTER+INNER)


def scan(root,fly,outer,work,minimap,targets):
    d=work/'bundle'
    probe=work/'arms.fa'
    for g in targets:
        target = genome(g,fly,outer)
        if g=='elegans':
            sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'ancestor'))
            from alternate import reduced
            target=work/'reduced.fa.gz'
            reduced(genome(g,fly,outer),root/'aliases.tsv',target)
            (d/'aliases.tsv').write_bytes((root/'aliases.tsv').read_bytes())
        cmd=[str(minimap),'-t1','-x','asm20','-c','-k12','-w6','-A2','-B3','-O6,24','-E2,1',
             '-n4','-m50','-s100','-p0.4','-N20',str(target),str(probe)]
        with subprocess.Popen(cmd,stdout=subprocess.PIPE) as proc, gzip.open(d/(g+'.paf.gz'),'wt') as out:
            for line in proc.stdout:
                r=line.decode().split()
                if r[0].split('|')[1]==g:
                    continue
                print(*r[:12],*(k for k in r[12:] if k.startswith(('tp:','AS:','s1:','s2:'))),file=out,sep='\t')
            if proc.wait():
                raise RuntimeError(g)
        print(g,'mapped',flush=True)


if __name__=='__main__':
    if sys.argv[1]=='extra':
        scan(*map(Path,sys.argv[2:]),PLUS)
    else:
        run(*map(Path,sys.argv[1:]))
