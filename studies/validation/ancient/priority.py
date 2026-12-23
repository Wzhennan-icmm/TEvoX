"""Audit selection of previous candidates after the topology-free search."""
import csv
from pathlib import Path
from statistics import median_low
import sys
from indels import components, edit_distance, fasta, rows


def run(folder, fly, output):
    edges = []
    for g, c, a, b, h, d, z, s, mq in rows(folder/'gaps.tsv'):
        edges.append(((g,c,int(a),int(b)),(h,d,int(z),int(z)),s == '-'))
    groups = list(components(edges))
    path = Path(__file__).resolve().parent.parent/'references'/'priority.tsv'
    kept = {r[0] for r in rows(folder/'calls.tsv') if r[-1] == '.'}
    output.mkdir()
    with (output/'priority.tsv').open('w') as f, (output/'edges.tsv').open('w') as evidence:
        print('id','component','long','joined','edges','expected','length_range','retained',sep='\t',file=f)
        print('id','long','contig','start','end','joined','target','cut','strand',sep='\t',file=evidence)
        for i,(c,a,b,*_) in enumerate(list(rows(path))[1:],1):
            label = f'P{i:02d}'
            idx, = [k for k,group in enumerate(groups) if any(
                u[:2] == ('droYak2',c) and abs(u[2]-int(a)) <= 20 and abs(u[3]-int(b)) <= 20 for u,v,s in group)]
            group = groups[idx]
            if label == 'P09':
                focus = group
            tag = f'G{idx+1:06d}'
            longs = sorted({u[0] for u,v,s in group})
            joins = sorted({v[0] for u,v,s in group})
            lens = [u[3]-u[2] for u,v,s in group]
            print(label, tag, ','.join(longs), ','.join(joins), len(group), len(longs)*len(joins),
                  f'{min(lens)}-{max(lens)}',int(tag in kept),sep='\t',file=f)
            for u,v,s in group:
                print(label,*u,*v[:3],'-' if s else '+',sep='\t',file=evidence)
    seqs = {}
    with (output/'P09.fa').open('wb') as fo:
        for g in sorted({u[0] for u,v,s in focus}):
            hits = [u for u,v,s in focus if u[0] == g]
            if any(s for u,v,s in focus if u[0] == g):
                raise ValueError('P09 was expected in parallel orientation')
            c, = {u[1] for u in hits}
            a, b = [median_low([u[k] for u in hits]) for k in (2,3)]
            seqs[g] = bytes(fasta(fly/(g+'.fa'))[c][a:b])
            fo.write(f'>{g}\n'.encode()+seqs[g]+b'\n')
    with (output/'P09.tsv').open('w') as fo:
        print('left','right','left_bp','right_bp','global_identity',sep='\t',file=fo)
        for g,x in seqs.items():
            for h,y in seqs.items():
                if g < h:
                    print(g,h,len(x),len(y),1-edit_distance(x,y)/max(len(x),len(y)),sep='\t',file=fo)


if __name__ == '__main__':
    run(*map(Path,sys.argv[1:]))
