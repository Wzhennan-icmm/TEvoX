"""Screen reciprocal flank projections against target annotations and the nine libraries."""
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
import argparse
import csv
from pathlib import Path
import subprocess
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
from tevox_orthology import edit_distance
from library import read, fasta, HEADER
from expand import CARRIERS, emit


def flankpairs(paf):
    hits=defaultdict(list)
    with paf.open() as f:
        for p in csv.reader(f,delimiter='\t'):
            if not 30<=int(p[11])<=254 or 'tp:A:P' not in p[12:]:
                continue
            left=p[0][-1]=='L'
            n,x,y=map(int,p[1:4])
            overhang=n-y if left else x
            if y-x<.6*n or int(p[9])<.75*int(p[10]) or overhang>35:
                continue
            pos=int(p[8])+overhang if left==(p[4]=='+') else int(p[7])-overhang
            hits[p[0]].append((p[5],pos,p[4]))
    for lid in sorted({k[:-1] for k in hits}):
        if not len(hits[lid+'L'])==len(hits[lid+'R'])==1:
            continue
        c,a,s=hits[lid+'L'][0]
        d,b,t=hits[lid+'R'][0]
        if (c,s)!=(d,t):
            continue
        yield lid,c,min(a,b),max(a,b),s,b-a if s=='+' else a-b


def scan(paf,table):
    paths=defaultdict(list)
    for lid,(c,a,b) in table.items():
        paths[c].append((a,b,lid))
    for values in paths.values():
        values.sort()
    for lid,c,a,b,s,n in flankpairs(paf):
        if n<40:
            continue
        v=paths[c]
        i,j=bisect_left(v,(a-40,)),bisect_right(v,(a+41,))
        found=[target for x,y,target in v[i:j] if abs(y-b)<=40]
        if len(found)==1:
            yield lid,found[0],s


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ['genomes','pairs','library','output']:
        p.add_argument('--'+k,type=Path,required=True)
    args=p.parse_args()
    d=args.output
    d.mkdir(parents=True)
    table, labels, sequences={}, {}, {}
    for sp,(key,_) in CARRIERS.items():
        data=fasta(next(args.genomes.glob(key+'.*.fa')))
        table[sp]={}
        for r in read(args.pairs/(sp+'.tsv')):
            c,a,b=r['contig'],int(r['start']),int(r['end'])
            table[sp][r['id']]=c,a,b
            labels[r['id']]=r['label']+'#'+r['class']
            sequences[r['id']]=bytes(data[c][a:b])
        del data
    y=set(scan(args.pairs/'Dyak.paf',table['Dere']))
    e=set((b,a,s) for a,b,s in scan(args.pairs/'Dere.paf',table['Dyak']))
    print('input pairs, reciprocal',len(y),len(e),len(y&e),flush=True)
    rows=[]
    with (d/'bodies.fa').open('xb') as out:
        for a,b,s in sorted(y&e):
            x,t=sequences[a],sequences[b]
            if s=='-':
                t=t.translate(bytes.maketrans(b'ACGT',b'TGCA'))[::-1]
            identity=1-edit_distance(x,t)/max(len(x),len(t))
            rows.append((a,b,s,labels[a],labels[b],len(x),len(t),round(identity,5)))
            if identity>=.7:
                out.write(b'>'+a.encode()+b'\n'+x+b'\n>'+b.encode()+b'\n'+t+b'\n')
    emit(d/'pairs.tsv','yak ere strand yak_label ere_label yak_len ere_len identity',rows)
    print('Body identity >=0.70',sum(r[-1]>=.7 for r in rows))
    if (d/'bodies.fa').stat().st_size:
        subprocess.run(['blastn','-task','blastn','-word_size','9','-evalue','1e-8','-dust','yes',
                        '-max_target_seqs','5126','-query',str(d/'bodies.fa'),'-subject',str(args.library),
                        '-outfmt','6 '+' '.join(HEADER),'-out',str(d/'hits.tsv')],check=True)
        byname=defaultdict(set)
        with (d/'hits.tsv').open() as f:
            for name,ref,n,u,v,x,y,bits,ev,sim,length in csv.reader(f,delimiter='\t'):
                if (int(v)-int(u)+1)/int(n)>=.6 and float(sim)>=70:
                    byname[name].add(ref)
        emit(d/'shared.tsv','yak ere reference',((a,b,ref) for a,b,*_ in rows
              for ref in sorted(byname[a]&byname[b])))


if __name__=='__main__':
    main()
