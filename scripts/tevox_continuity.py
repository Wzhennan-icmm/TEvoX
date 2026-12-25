#!/usr/bin/env python3
"""Check local continuity of donor cut sites in pre-oriented orthologous windows.

Coordinates are zero-based interbase positions. Input sequences are already
on the comparison strand. A local match cannot establish orthology or polarity.
"""
import argparse
from collections import Counter,defaultdict
import csv
import hashlib
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

from tevox_relic import identifier,write

VERSION = '0.5.0-alpha.23'
DONORS = 'locus_id species left right'.split()
WINDOWS = 'locus_id target contig start strand sequence'.split()
META = 'locus_id target contig start strand width context donors panel draws fingerprint'.split()
MEASURE = ('cut lo hi score runner left right left_peak right_peak gain arm_support '
           'core_support before after outer direct ge').split()
FIELDS = META+MEASURE
SUMMARY = ('locus_id target contig strand candidate low high context left right '
           'arm_support core_support margin offset gain shift_error context_error '
           'direct p adjusted decision').split()


def table(path,header):
    with path.open() as f:
        reader = csv.DictReader(f,delimiter='\t')
        if reader.fieldnames!=header:
            raise ValueError('expected '+' '.join(header))
        for r in reader:
            if None in r or not all(identifier(x) for x in r.values()):
                raise ValueError('malformed input')
            yield r


def digest(text):
    return hashlib.sha256(text.encode()).hexdigest()


def prepare(a,b,draws):
    donors = defaultdict(dict)
    for r in table(a,DONORS):
        k,s,l,h = r['locus_id'],r['species'],r['left'].upper(),r['right'].upper()
        if s in donors[k] or min(len(l),len(h))<84 or set(l+h)-set('ACGT'):
            raise ValueError('require distinct donors and 84 unambiguous bases per arm at '+k)
        donors[k][s] = (l[-216:],h[:216])
    windows = {}
    for r in table(b,WINDOWS):
        k,t = r['locus_id'],r['target']
        seq = r['sequence'].upper()
        if ((k,t) in windows or not 2<=len(donors[k])<=32 or t in donors[k] or
                r['strand'] not in ('+','-') or int(r['start'])<0 or
                not 168<=len(seq)<=20000 or set(seq)-set('ACGT')):
            raise ValueError('invalid, masked, self or duplicate target at '+k+' '+t)
        windows[k,t] = (r,seq)
    if not windows or set(donors)!={k for k,_ in windows}:
        raise ValueError('empty or unmatched input')
    for (k,t),(r,seq) in sorted(windows.items()):
        w = min(len(s) for pair in donors[k].values() for s in pair)
        data = {g:a[-w:]+b[:w] for g,(a,b) in sorted(donors[k].items())}
        sig = digest(seq+' '+' '.join(g+' '+s for g,s in data.items()))
        meta = [k,t,r['contig'],int(r['start']),r['strand'],len(seq),w,len(data),len(windows),draws,sig]
        seed = int(digest('continuity19 '+k+' '+t)[:8],16)
        yield meta,[len(data),w,draws,seed,seq,*data.values()]


def scan(args,out):
    helper = args.scanner
    if helper is None:
        here = Path(__file__).resolve().parent
        files = [p/'tevox-continuity-scan' for p in (here,here.parent/'build')]
        helper = next((p for p in files if p.is_file()),'tevox-continuity-scan')
    records = list(prepare(args.donors,args.windows,args.draws))
    threshold = 20*len(records)-1
    if args.draws<threshold:
        print(f'Warning: need at least {threshold} draws for this panel to reach adjusted 0.05',
              file=sys.stderr)
    request = ''.join(' '.join(map(str,[i,*data]))+'\n' for i,(_,data) in enumerate(records))
    lines = subprocess.check_output([helper],input=request,text=True).splitlines()
    if len(lines)!=len(records):
        raise ValueError('incomplete measurements')
    rows = []
    for i,((meta,_),line) in enumerate(zip(records,lines)):
        item,*values = line.split()
        if item!=str(i) or len(values)!=len(MEASURE):
            raise ValueError('invalid scanner output')
        rows.append([*meta,*values])
    write(out/'features.tsv',FIELDS,rows)


def validate(r,n):
    for x in ['start','width','context','donors','panel','draws']+MEASURE:
        r[x] = int(r[x])
    if (r['start']<0 or r['strand'] not in ('+','-') or not 168<=r['width']<=20000 or
            not 84<=r['context']<=216 or not 2<=r['donors']<=32 or r['panel']!=n or
            not 99<=r['draws']<=9999 or not 0<=r['ge']<=r['draws'] or
            len(r['fingerprint'])!=64 or set(r['fingerprint'])-set('0123456789abcdef') or
            not 0<=r['direct']<=64 or not 0<=r['core_support']<=r['arm_support']<=r['donors'] or
            (r['arm_support']>=2 and min(r['left'],r['right'])<18) or
            not -432<=r['runner']<=r['score']<=432 or
            not all(-144<=r[x]<=144 for x in ('left','right')) or
            not 0<=r['gain']<=288-r['left']-r['right'] or
            not 60<=r['lo']<=r['cut']<=r['hi']<=r['width']-60 or
            not all(60<=r[x]<=r['width']-60 for x in ('before','after','outer','left_peak','right_peak'))):
        raise ValueError('invalid continuity features for '+r['locus_id'])


def evaluate(r):
    c = r['cut']
    margin = r['score']-r['runner']
    offset = max(abs(r[x]-c) for x in ('left_peak','right_peak'))
    delta = max(abs(r['before']-c+12),abs(r['after']-c-12))
    outer = abs(r['outer']-c)
    p = (r['ge']+1)/(r['draws']+1)
    adjusted = min(1.,r['panel']*p)
    if r['arm_support']<2:
        decision = 'WEAK_ARM'
    elif r['core_support']<2:
        decision = 'WEAK_CORE'
    elif margin<8 or r['hi']-r['lo']>6:
        decision = 'AMBIGUOUS'
    elif offset>6 or r['gain']>10:
        decision = 'SPLIT'
    elif delta>4:
        decision = 'SHIFT'
    elif outer>6:
        decision = 'CONTEXT'
    elif r['draws']+1<20*r['panel']:
        decision = 'UNDERPOWERED'
    elif adjusted>.05:
        decision = 'BACKGROUND'
    else:
        decision = 'LOCAL_REVIEW'

    def coord(x):
        return r['start']+(x if r['strand']=='+' else r['width']-x)

    bounds = sorted([coord(r['lo']),coord(r['hi'])])
    return [r['locus_id'],r['target'],r['contig'],r['strand'],coord(c),*bounds,r['context'],
            r['left'],r['right'],r['arm_support'],r['core_support'],margin,offset,r['gain'],
            delta,outer,r['direct'],f'{p:.9g}',f'{adjusted:.9g}',decision]


def replay(out):
    data = list(table(out/'features.tsv',FIELDS))
    if not data or len({(r['locus_id'],r['target']) for r in data})!=len(data):
        raise ValueError('empty or duplicate records')
    for r in data:
        validate(r,len(data))
    if len({r['draws'] for r in data})!=1:
        raise ValueError('mixed draw counts')
    rows = [evaluate(r) for r in data]
    write(out/'summary.tsv',SUMMARY,rows)
    return Counter(r[-1] for r in rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--version',action='version',version='%(prog)s '+VERSION)
    p.add_argument('--donors',type=Path,help='84–216+ bases per arm, TSV '+' '.join(DONORS))
    p.add_argument('--windows',type=Path,help='168–20000 bases, TSV '+' '.join(WINDOWS))
    p.add_argument('--draws',type=int,help='99..9999 block shuffles, default 999')
    p.add_argument('--scanner',type=Path)
    p.add_argument('--replay',type=Path,help='reapply fixed rules to a result directory')
    p.add_argument('--output',type=Path,required=True,help='new directory')
    a = p.parse_args()
    if a.replay:
        if any(x is not None for x in (a.draws,a.scanner,a.donors,a.windows)):
            p.error('replay requires output alone')
    else:
        a.draws = 999 if a.draws is None else a.draws
        if not a.donors or not a.windows or not 99<=a.draws<=9999:
            p.error('need valid --donors, --windows and --draws')
    try:
        if a.output.exists():
            raise ValueError('use a new output directory')
        a.output.parent.mkdir(parents=True,exist_ok=True)
        with TemporaryDirectory(dir=a.output.parent) as tmp:
            out = Path(tmp)/'result'
            out.mkdir()
            if a.replay:
                shutil.copyfile(a.replay/'features.tsv',out/'features.tsv')
            else:
                scan(a,out)
            counts = replay(out)
            out.rename(a.output)
        print('Host continuity only.',dict(counts))
    except (ValueError,OSError,subprocess.CalledProcessError) as e:
        p.error(str(e))


if __name__=='__main__':
    main()
