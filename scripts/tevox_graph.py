#!/usr/bin/env python3
"""Transfer an observed short junction through a local, path-constrained variation graph.

Windows and anchors use tevox-structural coordinates. A bridge is a donor
whose cut was established independently. Full scan and replay report local
matches separately from orthology. Neither mode calls an empty allele.
"""
import argparse
from collections import Counter, defaultdict
import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory

from tevox_relic import write
from tevox_structural import WINDOWS, META, ANCHORS, placements, read

VERSION = '0.5.0-alpha.22'
RADIUS = 64
MODES = dict(linear=('pivot',), near=('pivot','near'), graph=('pivot','near','bridge'))
DONORS = MODES['graph']
PATHS = META + 'width sha256 symbols'.split()
STATS = ('offset donor score adjacent competitor reverse left_peak right_peak left_max right_max '
         'left right left12 right12 left36 right36 ambiguous diversity support').split()
FEATURES = 'locus_id sample mode'.split()+STATS
SAMPLE = ('locus_id sample group mode offset cut local decision reason contig strand '
          'anchor_left anchor_right anchor_outer').split()+STATS[1:]
SUMMARY = 'locus_id mode donors donor_groups targets local_pass supported groups decision'.split()
NETWORK = 'locus_id mode paths nodes edges branch_layers shared_edges'.split()
COMP = str.maketrans('ACGTN','TGCAN')
W = 2*RADIUS


def diverse(seq):
    x = seq[28:100]
    return len({x[i:i+3] for i in range(len(x)-2)})


def extract(r):
    x,c = r['sequence'],int(r['center'])
    if r['role'] not in DONORS or r['context']=='FAIL' or min(c,len(x)-c)<RADIUS:
        return None
    body = x[c-RADIUS:c+RADIUS]
    return None if 'N' in body or diverse(body)<20 else body


def anonymous(seqs):
    # A fresh map per graph layer. Preserves topology without a shared alphabet.
    books = [{} for _ in range(W)]
    return {key:''.join(book.setdefault(c,str(len(book))) for c,book in zip(s,books))
            for key,s in seqs.items()}


class Graph:
    """Layered allele DAG. Paths remain colored even through a common node."""
    def __init__(self, seqs):
        self.names = list(seqs)
        self.paths = {}
        self.incoming = [defaultdict(Counter) for _ in range(W)]
        for j,(name,seq) in enumerate(seqs.items()):
            if len(seq)!=W:
                raise ValueError('bad donor path length')
            previous = None
            for layer,base in zip(self.incoming,seq):
                layer[base][previous] |= 1<<j
                previous = base
            self.paths[name] = seq

    def counts(self):
        nodes = sum(len(x) for x in self.incoming)
        masks = [z for layer in self.incoming[1:] for x in layer.values() for z in x.values()]
        return [len(self.paths),nodes,len(masks),sum(len(x)>1 for x in self.incoming),
                sum(bool(z&(z-1)) for z in masks)]

    def gfa(self,prefix,out):
        def node(i,b):
            return f'{prefix}:{i}:{b}'
        for i,layer in enumerate(self.incoming):
            for b,edges in layer.items():
                print('S',node(i,b),b,sep='\t',file=out)
                if i:
                    for prev in edges:
                        print('L',node(i-1,prev),'+',node(i,b),'+','0M',sep='\t',file=out)
        for k,s in self.paths.items():
            path = ','.join(node(i,b)+'+' for i,b in enumerate(s))
            print('P',prefix+':'+k,path,'*',sep='\t',file=out)

    def align(self,seq):
        """Traverse colored edges, scoring every target offset in parallel.

        Integer bytes hold independent ungapped scores. Maximum per lane is
        2*(12*4+24*2+28) = 248. There is no carry or inter-offset borrowing.
        Splitting a state intersects the incoming path masks. Merging nodes
        never resets the surviving paths, including at the central edge.
        """
        n = len(seq)-W+1
        if n<=0:
            raise ValueError('target window must be at least 128 bp')
        match = {base:int.from_bytes(seq.encode().translate(
            bytes.maketrans(b'ACGTN',bytes(int(b==base) for b in 'ACGTN'))),'little')
                 for base in 'ACGT'}
        valid = (1<<(8*n))-1
        states = {None:[((1<<len(self.paths))-1,0,0)]}
        for i,layer in enumerate(self.incoming):
            dist = min(i,W-1-i)
            weight = 1 if dist<28 else 2 if dist<52 else 4
            nxt = defaultdict(list)
            for b,edges in layer.items():
                value = ((match[b]>>(8*i))&valid)*weight
                for prev,colors in edges.items():
                    for active,score,left in states[prev]:
                        shared = colors & active
                        if shared:
                            total = score+value
                            nxt[b].append((shared,total,total if i==RADIUS-1 else left))
            states = nxt
        out = {}
        for states_at_end in states.values():
            for colors,total,left in states_at_end:
                scores = tuple(x.to_bytes(n,'little') for x in (total,left,total-left))
                while colors:
                    bit = colors & -colors
                    out[self.names[bit.bit_length()-1]] = scores
                    colors ^= bit
        return out


def maximum(values):
    # Stable tie-breaking. A tie at another position fails the uniqueness gate.
    return max(values,default=0)


def peak(scores,names,index):
    points = [(maximum(scores[k][index]),k) for k in names]
    val = max(x for x,k in points)
    pos,k = min((scores[k][index].index(val),k) for x,k in points if x==val)
    return pos+RADIUS,k,val


def match_stats(x,y):
    return [sum(a==b for a,b in zip(x[i:j],y[i:j]))
            for i,j in ((52,64),(64,76),(28,64),(64,100))]


def arm_peak(scores,names,index,cut,first_tie):
    # Preserve the original leftmost coordinate for diagnostics except
    # when that coordinate conceals another optimum outside tolerance.
    pos,_,val = peak(scores,names,index)
    if not first_tie and abs(pos-cut)<=3:
        end = max(scores[k][index].rfind(bytes([val])) for k in names)+RADIUS
        if end>cut+3:
            pos = end
    return pos,val


def measure(graph,profiles,row,names,first_tie=False):
    if not names:
        return [-1,'NONE']+[0]*16+['-']
    scores,rev = profiles
    cut,k,top = peak(scores,names,0)
    x = cut-RADIUS
    l,ls = arm_peak(scores,names,1,cut,first_tie)
    r,rs = arm_peak(scores,names,2,cut,first_tie)
    adjacent = max(max(maximum(scores[t][0][max(x-3,0):x]),maximum(scores[t][0][x+1:x+4])) for t in names)
    distant = max(max(maximum(scores[t][0][:max(0,x-3)]),maximum(scores[t][0][x+4:])) for t in names)
    opposite = max(maximum(rev[t][0]) for t in names)
    s = row['sequence'][x:x+W]
    counts = [match_stats(graph.paths[t],s) for t in names]
    encoded = '/'.join(','.join(map(str,v)) for v in counts)
    return [cut,k,top,adjacent,distant,opposite,l,r,ls,rs,scores[k][1][x],scores[k][2][x],
            *counts[names.index(k)],s.count('N'),diverse(s),encoded]


def local_reason(f,names,groups):
    if not names:
        if int(f['offset'])!=-1 or f['support']!='-':
            raise ValueError('unexpected projection without donor')
        return 'NO_DONOR'
    x = {k:int(f[k]) for k in STATS if k not in ('donor','support')}
    counts = [list(map(int,s.split(','))) for s in f['support'].split('/')]
    if len(counts)!=len(names) or f['donor'] not in names:
        raise ValueError('donor support mismatch')
    for a,b,c,d in counts:
        if not (0<=a<=12 and 0<=b<=12 and a<=c<=a+24 and b<=d<=b+24):
            raise ValueError('bad shell counts')
    a,b,c,d = counts[names.index(f['donor'])]
    if ([a,b,c,d]!=[x[z] for z in ('left12','right12','left36','right36')]
            or x['score']!=x['left']+x['right']
            or not 2*(a+c)<=x['left']<=2*(a+c)+28
            or not 2*(b+d)<=x['right']<=2*(b+d)+28
            or not x['left']<=x['left_max']<=124 or not x['right']<=x['right_max']<=124
            or not 0<=max(x['adjacent'],x['competitor'])<=x['score']
            or not 0<=x['reverse']<=248 or not 0<=x['ambiguous']<=W
            or not 0<=x['diversity']<=70 or min(x.values())<0):
        raise ValueError('invalid path scores')
    if x['ambiguous']:
        return 'GAP'
    if x['diversity']<20:
        return 'LOW_COMPLEXITY'
    if x['score']-x['reverse']<10:
        return 'STRAND'
    if x['score']-x['competitor']<10 or x['score']-x['adjacent']<4:
        return 'AMBIGUOUS'
    if min(a,b)<6 or min(c,d)<17 or a+b<13 or c+d<39 or min(x['left'],x['right'])<62:
        return 'WEAK_ARM'
    if (max(abs(x[k]-x['offset']) for k in ('left_peak','right_peak'))>3 or
            x['left_max']+x['right_max']-x['score']>20):
        return 'DISCORDANT'
    if f['mode']!='linear':
        if not any(groups[k]!=groups[f['donor']] and min(a,b)>=4 and min(c,d)>=14
                   and a+b>=10 and c+d>=32 for k,(a,b,c,d) in zip(names,counts)):
            return 'ONE_DONOR_GROUP'
    return 'PASS'


def load(windows,anchors,replay):
    loci,roles,seen = defaultdict(dict),{},set()
    for r in read(windows,PATHS if replay else WINDOWS):
        k,t,g,u = (r[key] for key in ('locus_id','sample','group','role'))
        family = 'donor' if u in DONORS else u
        if ((k,t) in seen or u not in (*DONORS,'external','masked') or r['strand'] not in ('+','-')
                or r['context'] not in ('PASS','OPEN','FAIL') or int(r['start'])<0
                or roles.setdefault((k,g),family)!=family):
            raise ValueError('bad sample metadata, mixed role or duplicate')
        if replay:
            path = r['symbols']
            if (path!='-' and (u not in DONORS or r['context']=='FAIL'
                or len(path)!=W or set(path)-set('0123'))) or (len(r['sha256'])!=64
                or set(r['sha256'])-set('0123456789abcdef')):
                raise ValueError('bad graph symbols or digest')
        else:
            seq = r['sequence'].upper()
            if set(seq)-set('ACGTN'):
                raise ValueError('expected ACGTN')
            r.update(sequence=seq,width=len(seq),sha256=hashlib.sha256(seq.encode()).hexdigest())
        w,c = int(r['width']),int(r['center'])
        if not 0<c<w or (u=='external' and w<W) or (replay and r['symbols']!='-' and min(c,w-c)<RADIUS):
            raise ValueError('invalid window length or offset')
        loci[k][t] = r
        seen.add((k,t))
    if not loci:
        raise ValueError('empty input')
    geometry = defaultdict(lambda:defaultdict(list))
    refs = list(read(anchors,ANCHORS))
    for a in refs:
        key = a['locus_id'],a['sample']
        if (key not in seen or a['arm'] not in ('left','right','outer')
                or a['strand'] not in ('+','-') or a['verified'] not in ('RETURN','MAP','FAIL')
                or not 0<=int(a['start'])<int(a['end'])):
            raise ValueError('invalid anchor')
        geometry[key][a['arm']].append(a)
    return loci,refs,geometry


def mode_paths(rows,paths):
    return {mode:[k for k in paths if rows[k]['role'] in roles] for mode,roles in MODES.items()}


def scan(loci,out,first_tie):
    stats = []
    with (out/'variation.gfa').open('w') as gfa:
        print('H','VN:Z:1.0',sep='\t',file=gfa)
        for k,rows in loci.items():
            seqs = {t:extract(r) for t,r in rows.items()}
            paths = {t:s for t,s in seqs.items() if s}
            coded = anonymous(paths)
            graph = Graph(paths)
            graph.gfa(k,gfa)
            modes = mode_paths(rows,paths)
            for t,r in rows.items():
                r['symbols'] = coded.get(t,'-')
                if r['role']!='external':
                    continue
                seq = r['sequence']
                profiles = graph.align(seq),graph.align(seq.translate(COMP)[::-1])
                for mode,names in modes.items():
                    stats.append([k,t,mode,*measure(graph,profiles,r,names,first_tie)])
    write(out/'features.tsv',FEATURES,stats)


def evaluate(loci,geometry,out):
    samples,summaries,network = [],[],[]
    records = iter(read(out/'features.tsv',FEATURES))
    for k,rows in loci.items():
        if sum(r['role']=='pivot' for r in rows.values())!=1:
            raise ValueError('need one pivot per locus')
        groups = {t:r['group'] for t,r in rows.items()}
        paths = {t:r['symbols'] for t,r in rows.items() if r['symbols']!='-'}
        modes = mode_paths(rows,paths)
        local,accepted,accepted_groups = Counter(),Counter(),defaultdict(set)
        targets = [t for t,r in rows.items() if r['role']=='external']
        if not targets:
            raise ValueError('no external targets')
        for t in targets:
            r = rows[t]
            for mode,names in modes.items():
                f = next(records,None)
                if not f or (k,t,mode)!=(f['locus_id'],f['sample'],f['mode']):
                    raise ValueError('incomplete or mismatched graph features')
                reason = local_reason(f,names,groups)
                z = int(f['offset'])
                w = int(r['width'])
                if names and any(not RADIUS<=int(f[key])<=w-RADIUS
                                 for key in ('offset','left_peak','right_peak')):
                    raise ValueError('invalid projection coordinate')
                native = int(r['start'])+(z if r['strand']=='+' else w-z) if z>=0 else -1
                # Only now check geometry. The projected cut replaces the nominal center.
                status = [s for s,bounds in placements(dict(r,center=z),geometry[k,t])]
                decision = 'LOCAL_FAIL'
                if reason=='PASS':
                    local[mode]+=1
                    if r['context']=='FAIL':
                        decision = 'CONTEXT_FAIL'
                    elif not all(s=='LOCAL' for s in status):
                        decision = 'ANCHOR_FAIL'
                    else:
                        decision = 'SUPPORTED'
                        accepted[mode]+=1
                        accepted_groups[mode].add(groups[t])
                samples.append([k,t,groups[t],mode,z,native,'PASS' if reason=='PASS' else 'FAIL',
                                decision,reason,r['contig'],r['strand'],*status,*(f[x] for x in STATS[1:])])
        for mode,names in modes.items():
            graph = Graph({x:paths[x] for x in names})
            network.append([k,mode,*graph.counts()])
            n = len(accepted_groups[mode])
            ng = len({groups[t] for t in names})
            result = ('LINEAR_CONTROL' if mode=='linear' else 'MULTI_GROUP_REVIEW' if n>=2
                      else 'ONE_GROUP' if n else 'UNRESOLVED')
            summaries.append([k,mode,len(names),ng,len(targets),local[mode],accepted[mode],n,result])
    if next(records,None):
        raise ValueError('unexpected extra graph features')
    write(out/'network.tsv',NETWORK,network)
    write(out/'sample.tsv',SAMPLE,samples)
    write(out/'summary.tsv',SUMMARY,summaries)
    return Counter(r[-1] for r in summaries if r[1]=='graph')


def run(windows,anchors,output,replay=None,first_tie=False):
    output = Path(output)
    if output.exists() or output.is_symlink():
        raise ValueError('use a new output directory')
    if replay:
        windows,anchors = Path(replay)/'paths.tsv',Path(replay)/'anchors.tsv'
    loci,refs,geometry = load(windows,anchors,replay)
    output.parent.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as tmp:
        out = Path(tmp)/'results'
        out.mkdir()
        if replay:
            (out/'features.tsv').write_bytes((Path(replay)/'features.tsv').read_bytes())
        else:
            scan(loci,out,first_tie)
        write(out/'anchors.tsv',ANCHORS,([a[k] for k in ANCHORS] for a in refs))
        write(out/'paths.tsv',PATHS,([r[x] for x in PATHS] for rows in loci.values() for r in rows.values()))
        counts = evaluate(loci,geometry,out)
        out.rename(output)
    return counts


def main():
    p = argparse.ArgumentParser(prog='tevox-graph',description=__doc__)
    p.add_argument('--version',action='version',version='%(prog)s '+VERSION)
    p.add_argument('--windows',type=Path,help='oriented tevox-structural TSV. Extra donor role: bridge')
    p.add_argument('--anchors',type=Path,help='independent tevox-structural anchors TSV')
    p.add_argument('--replay',type=Path,help='archived paths, scores and anchors')
    p.add_argument('--first-tie',action='store_true',help='reproduce initial asymmetric arm tie rule')
    p.add_argument('--output',type=Path,required=True)
    a = p.parse_args()
    if (a.replay and (a.windows or a.anchors or a.first_tie)) or (not a.replay and not (a.windows and a.anchors)):
        p.error('use --windows with --anchors, or --replay')
    try:
        print('Conditional transfer only.',dict(run(a.windows,a.anchors,a.output,a.replay,a.first_tie)))
    except (ValueError,OSError) as e:
        p.error(str(e))


if __name__=='__main__':
    main()
