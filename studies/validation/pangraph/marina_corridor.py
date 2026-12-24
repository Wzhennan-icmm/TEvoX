"""Measure sample-specific 24-column correspondences without inventing bases."""
from collections import defaultdict, Counter
from itertools import combinations
from pathlib import Path
import csv
import gzip
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
from marina_live import NEAR, LONG, rows, write, fasta_records

HSP = 'source target qstart qend sstart send cigar'.split()
EDGES = 'source target n_forward n_reverse reciprocal retained'.split()
CORRIDOR = ('target group left_gap right_gap dm_cut short_cut_hits interval_cuts '
            'to_short to_other_group other_only other_longest_run').split()
MARKERS = 'target marker offset reachable route'.split()
CUT = 2998
RAD = 12


def measured(root,out):
    path = root/'a17/split/outer.fa'
    with TemporaryDirectory(dir=out) as td:
        f = Path(td)/'panel.fa'
        with f.open('w') as handle:
            for name,raw in fasta_records(path):
                if name not in LONG:
                    print('>'+name,raw.decode(),sep='\n',file=handle)
        cmd = ['blastn','-task','blastn','-query',str(f),'-subject',str(f),
               '-word_size','7','-dust','yes','-reward','1','-penalty','-1',
               '-gapopen','3','-gapextend','2','-evalue','1e-7','-max_target_seqs','100',
               '-outfmt','6 qseqid sseqid qstart qend sstart send length pident qseq sseq']
        hsps = []
        for line in subprocess.check_output(cmd,text=True).splitlines():
            x,y,q,e,s,t,n,identity,a,b = line.split()
            if x==y or int(n)<100 or float(identity)<65:
                continue
            ops = ''.join('D' if u=='-' else 'I' if v=='-' else '=' if u==v else 'X'
                          for u,v in zip(a,b))
            cigar = ''.join(str(len(m[0]))+m[0][0] for m in re.finditer(r'=+|X+|I+|D+',ops))
            hsps.append([x,y,q,e,s,t,cigar])
        with gzip.open(out/'hsps.tsv.gz','wt') as handle:
            writer = csv.writer(handle,delimiter='\t',lineterminator='\n')
            writer.writerow(HSP)
            writer.writerows(sorted(hsps))
    cuts = [(r['target'],int(NEAR[r['target']])-int(r['a'])) for r in rows(root/'a17/split/outer.tsv')
            if r['target'] in NEAR]
    write(out/'cuts.tsv',['sample','offset'],cuts)


def passing(ops):
    """All centers backed by one contiguous two-sided HSP."""
    for run in re.finditer(r'[=X]{24,}',ops):
        for i in range(run.start()+RAD,run.end()-RAD+1):
            a,b = ops.count('=',i-RAD,i),ops.count('=',i,i+RAD)
            if a+b>=17 and min(a,b)>=6:
                yield i


def directed(hsps):
    mapped,eligible = {},set()
    for r in hsps:
        a,b,c,d = [int(r[k]) for k in 'qstart qend sstart send'.split()]
        if not (1<=a<=b<=6000 and 1<=min(c,d)<=max(c,d)<=6000):
            raise ValueError('malformed HSP')
        cigar = r['cigar']
        if not re.fullmatch(r'(?:[1-9]\d*[=XID])+',cigar):
            raise ValueError('bad comparison runs')
        parts = re.findall(r'(\d+)([=XID])',cigar)
        if sum(int(n) for n,t in parts)>12000:
            raise ValueError('oversized HSP')
        ops = ''.join(t*int(n) for n,t in parts)
        if len(ops)<100 or ops.count('=')/len(ops)<0.64999:
            raise ValueError('unqualified HSP')
        i,j = a-1,c-1
        step = 1 if d>c else -1
        cuts = set(passing(ops)) if step==1 else set()
        for index,op in enumerate(ops):
            if op in '=X':
                v = j if step==1 else -(j+1)
                if mapped.setdefault(i,v)!=v:
                    mapped[i] = None
                if index in cuts:
                    eligible.add((i,j))
            i += op!='D'
            j += step*(op!='I')
        if i!=b or j!=d-1+step:
            raise ValueError('mismatched comparison coordinates')
    return {(i,j) for i,j in eligible if all(mapped.get(i+a)==j+a for a in range(-RAD,RAD))}


def components(graph):
    unseen = set(graph)
    while unseen:
        seed = unseen.pop()
        found,stack = {seed},[seed]
        while stack:
            edges = graph[stack.pop()]&unseen
            stack.extend(edges)
            unseen.difference_update(edges)
            found.update(edges)
        yield found


def evidence(src):
    h = defaultdict(list)
    with gzip.open(src/'hsps.tsv.gz','rt') as f:
        reader = csv.DictReader(f,delimiter='\t')
        if reader.fieldnames!=HSP:
            raise ValueError('unexpected HSP columns')
        for r in reader:
            h[r['source'],r['target']].append(r)
    targets = {r['target']:r for r in rows(src/'source.tsv') if r['target']!='elegansHK'}
    names = sorted(set(targets)|set(NEAR))
    if set(k for pair in h for k in pair)!=set(names):
        raise ValueError('missing query')
    pairs,graph = [],defaultdict(set)
    for a,b in combinations(names,2):
        forward = directed(h[a,b])
        back = directed(h[b,a])
        pair = forward & {(j,i) for i,j in back}
        for i,j in pair:
            graph[a,i].add((b,j))
            graph[b,j].add((a,i))
        pairs.append([a,b,len(forward),len(back),len(pair)])
    kept = Counter()
    index = {}
    for part in components(graph):
        point = dict(part)
        if len(point)!=len(part):
            continue
        for node in part:
            index[node] = point
            for other in graph[node]:
                if node[0]<other[0]:
                    kept[node[0],other[0]]+=1
    return targets,index,graph,[r+[kept[r[0],r[1]]] for r in pairs]


def longest(values):
    best = n = 0
    for x in values:
        n = n+1 if x else 0
        best = max(best,n)
    return best


def replay(src,out):
    targets,index,graph,pairs = evidence(src)
    cuts = {r['sample']:int(r['offset']) for r in rows(src/'cuts.tsv')}
    if set(cuts)!=set(NEAR) or cuts['dm6']!=CUT:
        raise ValueError('missing short controls')
    markers,stats = [],[]
    merged_cross,merged_other = 0,0
    group = {t:('suzukii_group' if t=='takahashii' else v['group']) for t,v in targets.items()}
    for t,r in sorted(targets.items()):
        for p in (1950,2460,CUT,3750):
            j = index.get(('dm6',p),{}).get(t)
            route = 'NONE' if j is None else 'DIRECT' if (t,j) in graph['dm6',p] else 'INDIRECT'
            markers.append([t,p,j if j is not None else '.',int(j is not None),route])
        support = [p for p in range(RAD,6001-RAD) if t in index.get(('dm6',p),{})]
        left = min((CUT-p for p in support if p<=CUT),default='.')
        right = min((p-CUT for p in support if p>=CUT),default='.')
        hits = sum(t in index.get(key,{}) for key in cuts.items())
        n_short,n_cross,novel,trace = 0,0,0,[]
        for p in range(int(r['lo'])+RAD,int(r['hi'])-RAD+1):
            points = index.get((t,p),{})
            short = any(x in NEAR for x in points)
            cross = any(x in targets and targets[x]['group']!=r['group'] for x in points)
            if any(x in group and group[x]!=group[t] for x in points):
                merged_cross += 1
                merged_other += int(not short)
            n_short += short
            n_cross += cross
            novel += cross and not short
            trace.append(cross)
        stats.append([t,r['group'],left,right,int(CUT in support),hits,len(trace),n_short,n_cross,
                      novel,longest(trace)])
    print('Merging takahashii with the suzukii group gives',merged_cross,
          'cross-group positions, including',merged_other,'without a short-type projection')
    write(out/'edges.tsv',EDGES,pairs)
    write(out/'markers.tsv',MARKERS,markers)
    write(out/'corridor.tsv',CORRIDOR,stats)


if __name__=='__main__':
    op,source,dest = sys.argv[1:]
    if op=='measure':
        measured(Path(source),Path(dest))
        source = dest
    elif op!='replay':
        raise ValueError(op)
    replay(Path(source),Path(dest))
