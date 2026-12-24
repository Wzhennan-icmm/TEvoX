"""Conservative same-locus audit of the two yakuba repeat groups."""
from testsites_live import TARGETS, read, write, Path, assembly, fasta_records
from collections import Counter, defaultdict
import sys, re, gzip

FIELDS = ('key center target contig strand missing_left missing_right '
          'distal_span delta_to_native left48 right48 inner_span state').split()


def project(r):
    sign = 1 if r['strand'] == '+' else -1
    i = int(r['qstart']) if sign == 1 else int(r['qend']) - 1
    j = int(r['tstart'])
    d = {}
    for n, op in re.findall(r'(\d+)([=XID])', r['cigar']):
        for _ in range(int(n)):
            if op in '=X':
                d[i] = (j if sign == 1 else -1-j, op == '=')
            if op != 'D':
                i += sign
            if op != 'I':
                j += 1
    if (i != (int(r['qend']) if sign == 1 else int(r['qstart'])-1)
            or j != int(r['tend'])):
        raise ValueError('inconsistent CIGAR')
    return d


def count(d, a, b):
    return sum(d[i][1] for i in range(a, b) if i in d)


def near(d, cut, left):
    starts = range(cut-1, cut-6, -1) if left else range(cut, cut+5)
    if count(d, cut-48 if left else cut, cut if left else cut+48) < 30:
        return None
    return next((d[i][0]+cut-i for i in starts if i in d), None)


def classify(hits, size, row, gaps):
    if any(len(hits[x]) != 1 for x in 'LR'):
        return 'NO_UNIQUE_ARMS'
    c, z, l = hits['L'][0]
    b, s, r = hits['R'][0]
    if c != b or s != z:
        return 'DISCORDANT'
    a, u = max(l), min(r)
    dl, dr = 1499-a, u
    span = r[u][0]-l[a][0]-1
    row[3:11] = [c, z, dl, dr, span, span-size-dl-dr, count(l,1452,1500), count(r,0,48)]
    x, y = near(l,1500,True), near(r,0,False)
    if x is None or y is None:
        return 'DISTAL_ONLY'
    row[11] = y-x
    if abs(y-x)<=8:
        mode, cut = 'J', 1500
    elif abs(y-x-size)<=10:
        mode, cut = 'N', 1500+size
    else:
        return 'OTHER_SPAN'
    if len(hits[mode]) == 1:
        t, w, d = hits[mode][0]
        p, q = near(d,1500,True), near(d,cut,False)
        if (t,w)==(c,z) and p is not None and q is not None and abs(p-x)<=8 and abs(q-y)<=8:
            if mode == 'N' and count(d,1500,cut) >= 0.8*size:
                return 'RETAINED'
            if mode == 'J' and all(i in d and d[i][0]==p+i-1500 for i in range(1488,1512)):
                gaps[c].append((row[0],abs(p)))
                return 'CHECK_JOIN'
    return 'NO_SPAN_CONFIRMATION'


def run(src, out, base=None):
    meta = list(read(src/'source.tsv'))
    out.mkdir(exist_ok=True,parents=True)
    rows, stats, checks, copies = [], [], [], []
    if not base:
        flags={(r['key'],r['target']):int(r['ambiguous']) for r in read(src/'joins.tsv')}
    for name,t in TARGETS.items():
        lookup=defaultdict(lambda:defaultdict(list))
        for r in read(src/(name+'.tsv.gz')):
            if int(r['mapq']) < 30 or int(r['matches']) < .75*int(r['span']):
                continue
            d=project(r)
            if len(d)>=500:
                lookup[r['query'][:-1]][r['query'][-1]].append((r['contig'],r['strand'],d))
        gaps=defaultdict(list)
        by_key={}
        for a in meta:
            k=a['key']
            row=[k,a['center'],name]+['.']*9
            row.append(classify(lookup[k],int(a['end'])-int(a['start']),row,gaps))
            rows.append(row)
            by_key[k]=row
        if gaps:
            if base:
                flags={}
                path=base/'fly'/(t+'.fa') if t.startswith('dro') else assembly(base,t)
                for c,seq in fasta_records(path):
                    for k,p in gaps.get(c,[]):
                        flags[k,name]=int(bool(set(seq[p-12:p+12])-set(b'ACGT')))
            for c in sorted(gaps):
                for k,p in gaps[c]:
                    bad=flags[k,name]
                    checks.append([k,name,c,p,bad])
                    by_key[k][-1]='AMBIGUOUS' if bad else 'SHORT'
        states=Counter(x[-1] for x in by_key.values())
        stats.append([name,len(by_key),sum(row[3]!='.' for row in by_key.values()),
                      states['DISTAL_ONLY'], states['SHORT'], states['RETAINED']])
        if name in ['erecta','ereGCA']:
            counts={}
            for line in (src/(name+'.copies.tsv')).read_text().splitlines():
                if line.startswith('X\t'):
                    _,k,n=line.split()
                    counts[k]=int(n)
            gapped=defaultdict(list)
            with gzip.open(src/(name+'.gapped.tsv.gz'),'rt') as g:
                for line in g:
                    k,c,m,a,b,u,v,n,h,gaps,e,bits=line.split()
                    gapped[k].append((int(b)-int(a)+1,int(h),int(n)))
            for r in meta:
                k=r['key']
                size=int(r['end'])-int(r['start'])
                hsps=gapped[k]
                copies.append([k,r['center'],name,counts[k],size,
                               max((a for a,h,n in hsps),default=0),
                               max((h for a,h,n in hsps),default=0),
                               sum(a*5>=size*4 and h*5>=n*4 for a,h,n in hsps)])
    write(out/'transfer.tsv',FIELDS,rows)
    write(out/'summary.tsv','target n paired distal_only short retained'.split(),stats)
    write(out/'copies.tsv','key center target ungapped_hits length max_query_bp max_identities hsps_80_80'.split(),copies)
    write(out/'joins.tsv','key target contig cut ambiguous'.split(),checks)


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))
