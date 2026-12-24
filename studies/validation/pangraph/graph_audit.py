"""Independent pairing, orientation and path-score checks on real fly windows."""
from collections import Counter,defaultdict
import hashlib
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory
from graph_sim import tg,read

BRIDGES = ('droYak2','droEre1')
CHECK = ('locus_id sample mode width score mirrored_score neutral_score local mirrored_local '
         'neutral_local cut mirrored_cut neutral_cut offset mirrored_offset neutral_offset').split()
MAPS = 'locus_id sample anchor strand count contig bridge_cut window_start window_strand window_contig'.split()
SCALAR = 'locus_id sample donor strand placements packed_sha256 scalar_sha256'.split()
OVERVIEW = 'test comparisons conflicts'.split()


def projection(fly,windows):
    # Derive candidate input positions from the pivot metadata alone. Neither
    # the target window nor coordinates.tsv nor any target PAF enters here.
    pivots = defaultdict(dict)
    bridges = {}
    for r in windows:
        k = r['locus_id']
        if k=='MARINA':
            continue
        if r['role']=='pivot':
            if r['sample']!='dm6' or r['strand']!='+':
                raise ValueError('unexpected reference')
            pivots[r['contig']][k] = int(r['start'])+int(r['center'])
        if r['role']=='bridge':
            bridges[k,r['sample']] = r
    points = defaultdict(list)
    with_data = []
    for label in BRIDGES:
        paf = fly/('dm6_'+label+'.paf')
        with paf.open() as f:
            for line in f:
                fields = line.rstrip().split('\t')
                chrom,_,qs,qe,z,contig,_,lo,hi = fields[:9]
                qs,qe,lo,hi = map(int,(qs,qe,lo,hi))
                if (not 40<=int(fields[11])<255 or 'tp:A:P' not in fields[12:]
                        or min(qe-qs,hi-lo)<600):
                    continue
                todo = sorted((x,k) for k,x in pivots[chrom].items() if qs+300<=x<=qe-300)
                if not todo:
                    continue
                cigar = next(t[5:] for t in fields[12:] if t.startswith('cg:Z:'))
                tokens = re.findall(r'(\d+)([=XID])',cigar)
                # Walk in forward query coordinates, counting reference-consuming
                # operations independently. Ignore windows spanning any gap.
                q,t,step = (qs,lo,1) if z=='+' else (qs,hi,-1)
                ranges = []
                for n,op in (tokens if z=='+' else reversed(tokens)):
                    n = int(n)
                    if op in '=X':
                        if ranges and ranges[-1][1:]==[q,t]:
                            ranges[-1][1:]=[q+n,t+step*n]
                        else:
                            ranges.append([q,q+n,t+step*n])
                    if op!='D':
                        q+=n
                    if op!='I':
                        t+=step*n
                if q!=qe or t!=(hi if z=='+' else lo):
                    raise ValueError('inconsistent CIGAR')
                for x,k in todo:
                    for a,b,end in ranges:
                        if a+8<=x<=b-8:
                            mapped = end+step*(x-b)
                            if lo+300<=mapped<=hi-300:
                                points[k,label].append((x,z,contig,mapped))
                            break
    for (k,label),r in sorted(bridges.items()):
        matches = points[k,label]
        if len(matches)!=1:
            raise ValueError('bridge is not a unique projection')
        x,z,c,p = matches[0]
        if r['center']!='300':
            raise ValueError('unexpected donor width')
        with_data.append([k,label,x,z,len(matches),c,p,r['start'],r['strand'],r['contig']])
    return with_data


def scalar_scan(windows):
    donors = defaultdict(dict)
    for r in windows:
        if r['role'] in tg.DONORS:
            sequence = tg.extract(r)
            if sequence:
                donors[r['locus_id']][r['sample']] = sequence
    result = []
    for r in windows:
        if r['role']!='external':
            continue
        key = r['locus_id']
        s = r['sequence']
        dag = tg.Graph(donors[key])
        for z,target in [('+',s),('-',s.translate(tg.COMP)[::-1])]:
            scores = dag.align(target)
            for k,donor in donors[key].items():
                # Scalar, path by path, base by base. No graph operations.
                simple = bytearray()
                for j in range(len(target)-127):
                    left = right = 0
                    for i in range(64):
                        w = 4 if i<12 else 2 if i<36 else 1
                        left+=w*(donor[63-i]==target[j+63-i])
                        right+=w*(donor[64+i]==target[j+64+i])
                    simple.extend((left+right,left,right))
                packed = bytes(x for triplet in zip(*scores[k]) for x in triplet)
                result.append([key,r['sample'],k,z,len(packed)//3,hashlib.sha256(packed).hexdigest(),
                               hashlib.sha256(simple).hexdigest()])
    return result


def rescore(windows,base,rev):
    records = []
    for x in windows:
        r = x.copy()
        n = len(r['sequence'])
        if rev:
            r.update(sequence=r['sequence'].translate(tg.COMP)[::-1],
                     center=n-int(r['center']),strand='-' if r['strand']=='+' else '+')
        if r['role']=='external':
            r['center'] = n-1 if rev else 1
        records.append([r[k] for k in tg.WINDOWS])
    with TemporaryDirectory(dir=base) as folder:
        d = Path(folder)
        tg.write(d/'w',tg.WINDOWS,records)
        tg.write(d/'a',tg.ANCHORS,[])
        tg.run(d/'w',d/'a',d/'graph',first_tie=True)
        return read(d/'graph/sample.tsv')


def measure(fly,panel,live,out):
    out.mkdir(parents=True)
    windows = read(panel/'windows.tsv')
    tg.write(out/'bridges.tsv',MAPS,projection(fly,windows))
    width = {(r['locus_id'],r['sample']):len(r['sequence']) for r in windows}
    rows = []
    for a,b,c in zip(read(live/'sample.tsv'),rescore(windows,out,True),rescore(windows,out,False)):
        for k in ('locus_id','sample','mode'):
            if a[k]!=b[k] or a[k]!=c[k]:
                raise ValueError('target order changed')
        rows.append([a['locus_id'],a['sample'],a['mode'],width[a['locus_id'],a['sample']],
                     *(row[k] for k in ('score','local','cut','offset') for row in (a,b,c))])
    tg.write(out/'transform.tsv',CHECK,rows)
    tg.write(out/'scalar.tsv',SCALAR,scalar_scan(windows))
    summarize(out,out)


def summarize(src,out):
    counts,errors = Counter(),Counter()
    def check(test,ok,n=1):
        counts[test]+=n
        if not ok:
            errors[test]+=n
    for r in tg.read(src/'bridges.tsv',MAPS):
        check('pair_projection',int(r['count'])==1 and r['strand']==r['window_strand']
              and r['contig']==r['window_contig'] and int(r['bridge_cut'])==300+int(r['window_start']))
    for r in tg.read(src/'scalar.tsv',SCALAR):
        check('scalar_'+r['strand'],r['packed_sha256']==r['scalar_sha256'],int(r['placements']))
    for r in tg.read(src/'transform.tsv',CHECK):
        check('remove_center_and_anchors',all(r[k]==r['neutral_'+k] for k in ('score','local','cut','offset')))
        check('reverse_score',r['score']==r['mirrored_score'])
        check('reverse_pass',r['local']==r['mirrored_local'])
        if 'PASS' in (r['local'],r['mirrored_local']):
            check('reverse_cut',r['cut']==r['mirrored_cut'] and
                  int(r['offset'])+int(r['mirrored_offset'])==int(r['width']))
    if (counts['pair_projection'],counts['reverse_score']) not in ((176,203*3),(158,168*3),(113,116*3)):
        raise ValueError('incomplete audit tables')
    out.mkdir(parents=True,exist_ok=True)
    tg.write(out/'checks.tsv',OVERVIEW,([k,n,errors[k]] for k,n in sorted(counts.items())))
    print((out/'checks.tsv').read_text())


if __name__=='__main__':
    {'measure':measure,'replay':summarize}[sys.argv[1]](*map(Path,sys.argv[2:]))
