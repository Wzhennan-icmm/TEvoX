"""Prepare conditional deletion probes and target windows for tevox_graph."""
from pathlib import Path
from collections import defaultdict
import re
import sys
from tempfile import TemporaryDirectory

from copies_measure import assembly, read, write, fasta_records, rc, fasta
from collections import Counter
from testsites_live import TARGETS
from testsites_score import project
import tevox_graph as graph

PAD = 512


def select(src):
    eligible = defaultdict(dict)
    for r in read(src/'transfer.tsv'):
        if r['state']=='DISTAL_ONLY':
            eligible[r['key']][r['target']] = r
    keys = {k for k,rows in eligible.items() if {'erecta','ereGCA'} <= rows.keys()}
    if len(keys)!=7:
        raise ValueError('unexpected paired panel')
    return {k:eligible[k] for k in sorted(keys)}


def mapped(src, name, panel):
    by_arm = defaultdict(lambda: defaultdict(list))
    for r in read(src/(name+'.tsv.gz')):
        k,arm = r['query'][:-1],r['query'][-1]
        if k not in panel or arm not in 'LR' or name not in panel[k]:
            continue
        if int(r['mapq'])<30 or int(r['matches'])<.75*int(r['span']):
            continue
        d = project(r)
        if len(d)>=500:
            by_arm[k][arm].append((r,d))
    for k,rows in panel.items():
        if name not in rows:
            continue
        expected = rows[name]
        (left,dl), = by_arm[k]['L']
        (right,dr), = by_arm[k]['R']
        contig, z = expected['contig'], expected['strand']
        if any((a['contig'],a['strand'])!=(contig,z) for a in (left,right)):
            raise ValueError('discordant anchor')
        lo, hi = dl[max(dl)][0]+1, dr[min(dr)][0]
        if hi-lo != int(expected['distal_span']) or hi <= lo:
            raise ValueError('unexpected bracket geometry')
        if z=='-':
            lo,hi = -hi,-lo
        yield k,contig,lo,hi,z,left,right


def genome(path, jobs):
    for c,seq in fasta_records(path):
        for job in jobs.pop(c,[]):
            yield c, seq, job
    if jobs:
        raise ValueError('unknown contig')


def extension(base, src, out):
    # Sensitivity analysis only. The extension uses yakuba alone and
    # never maximizes a graph score in any target.
    rows = list(read(src/'source.tsv'))
    groups = {r['key']:r['center'] for r in rows}
    by_group = defaultdict(list)
    raw = []
    for k,s in fasta(base/'a21/seeds/contexts.fa'):
        if k not in groups:
            continue
        left, right = s[:120], rc(s[-120:])
        n = next((j for j in range(120) if left[-j-1]!=right[-j-1]),120)
        by_group[groups[k]].append((left,n))
        raw.append((k,groups[k],n))
    if len(raw)!=15:
        raise ValueError('incomplete sensitivity panel')
    shifts = {}
    for g,values in by_group.items():
        shifts[g] = 0
        for n in range(1,121):
            counts = Counter(s[-n:] for s,m in values if m>=n)
            if 4*max(counts.values(),default=0)<3*len(values):
                break
            shifts[g] = n
    write(out/'extensions.tsv','key center inverted_bp group_extension'.split(),
          [[k,g,n,shifts[g]] for k,g,n in sorted(raw)])
    return {k:shifts[g] for k,g in groups.items()}


def live(base, out, extended=False, keep_pair=False):
    src = base/'a21/testsites/bundle'
    panel = select(src)
    shifts = extension(base,src,out) if extended else {}
    jobs = defaultdict(list)
    for r in read(src/'source.tsv'):
        if r['key'] in panel:
            jobs[r['contig']].append(r)
    windows,anchors,brackets = [],[],[]
    for c, seq, r in genome(assembly(base,TARGETS['yakuba']),jobs):
        k,a,b = r['key'], int(r['start']), int(r['end'])
        a -= shifts.get(k,0)
        b += shifts.get(k,0)
        if keep_pair:
            if not extended or seq[a:a+2] != seq[b-2:b]:
                raise ValueError("unverified candidate duplication")
            # Remove only one duplicate, centering the retained word at the cut.
            a += 1
            b -= 1
        s = (seq[a-64:a]+seq[b:b+64]).decode()
        if len(s)!=128 or set(s)-set('ACGT'):
            raise ValueError('invalid excision')
        # Separate virtual contig with 0-based local coordinates.
        windows.append([k,'excised','yakuba','pivot','virtual_'+k,0,'+',64,'OPEN',s])
    for name,t in TARGETS.items():
        if name=='yakuba':
            continue
        path = base/'fly'/(t+'.fa') if t.startswith('dro') else assembly(base,t)
        for k,c,a,b,z,l,r in mapped(src,name,panel):
            jobs[c].append((k,a,b,z,l,r))
        for c, seq, (k,a,b,z,l,r) in genome(path,jobs):
            if a<PAD or b+PAD>len(seq):
                raise ValueError('clipped interval')
            s = re.sub('[^ACGT]','N',seq[a-PAD:b+PAD].decode().upper())
            if z=='-':
                s = rc(s)
            group = 'erecta' if name in ('erecta','ereGCA') else name
            windows.append([k,name,group,'external',c,a-PAD,z,len(s)//2,'OPEN',s])
            for arm,m in [('left',l),('right',r)]:
                anchors.append([k,name,arm,c,m['tstart'],m['tend'],z,'MAP'])
            brackets.append([k,name,c,a,b,z])
    if len(windows)!=40 or len(anchors)!=66:
        raise ValueError('unexpected target panel')
    with TemporaryDirectory(dir=out.parent) as tmp:
        tmp = Path(tmp)
        write(tmp/'windows.tsv',graph.WINDOWS,windows)
        write(tmp/'anchors.tsv',graph.ANCHORS,anchors)
        graph.run(tmp/'windows.tsv',tmp/'anchors.tsv',tmp/'projection')
        for table in ['features','paths','anchors','summary','sample','network']:
            (out/(table+'.tsv')).write_bytes((tmp/'projection'/(table+'.tsv')).read_bytes())
    write(out/'brackets.tsv','locus_id sample contig start end strand'.split(),brackets)


if __name__=='__main__':
    base, out = map(Path,sys.argv[1:])
    live(base,out)
    (out/'extended').mkdir()
    live(base,out/'extended',True)
    (out/"target_pair").mkdir()
    live(base,out/"target_pair",True,True)
