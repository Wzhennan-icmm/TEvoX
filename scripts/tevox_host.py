#!/usr/bin/env python3
"""Test whether a candidate junction localizes in an oriented syntenic window.

Input coordinates are zero-based and half-open. Supply pre-oriented flank
sequences from at least two independent species. Searches use no TE labels.
Outputs report host sequence localization only, never an allele or tree call.
"""
import argparse
import csv
import hashlib
from pathlib import Path
import shutil
import sys
import subprocess
from collections import defaultdict, Counter
from tevox_relic import write, identifier

VERSION = '0.5.0-alpha.20'
DONORS = 'locus_id species left right'.split()
WINDOWS = 'locus_id target contig start strand sequence'.split()
META = 'locus_id target contig start strand width n_targets n_species draws fingerprint'.split()
HIT = 'cut score runner lo hi left_peak right_peak left_score right_score supported ge'.split()
FIELDS = META + ['shift'] + HIT
REPORT = 'locus_id target contig strand candidate low high left_score right_score margin arm_offset shift_error p adjusted decision'.split()
SHIFTS = (-12,0,12)


def table(path,fields):
    with path.open() as f:
        t = csv.DictReader(f,delimiter='\t')
        if t.fieldnames!=fields:
            raise ValueError('expected '+' '.join(fields))
        for r in t:
            if None in r or not all(identifier(x) for x in r.values()):
                raise ValueError('malformed input record')
            yield r


def digest(s):
    return hashlib.sha256(s.encode()).hexdigest()


def prepare(donor_path,window_path,draws):
    donors = defaultdict(dict)
    for r in table(donor_path,DONORS):
        k,g = r['locus_id'],r['species']
        a,b = r['left'].upper(),r['right'].upper()
        if g in donors[k] or min(len(a),len(b))<48 or set(a+b)-set('ACGT'):
            raise ValueError('need unique species with 48 called bases on each side at '+k)
        donors[k][g] = a[-48:]+b[:48]
    windows = {}
    for r in table(window_path,WINDOWS):
        k,t = r['locus_id'],r['target']
        seq = r['sequence'].upper()
        if ((k,t) in windows or t in donors[k] or not 2<=len(donors[k])<=32 or
                r['strand'] not in ('+','-') or int(r['start'])<0 or
                not 100<=len(seq)<=20000 or set(seq)-set('ACGT')):
            raise ValueError('invalid, masked, self or duplicate target at '+k+' '+t)
        windows[k,t] = (r,seq)
    if not windows or set(donors)!={k for k,_ in windows}:
        raise ValueError('empty or unmatched donor panel')
    for (k,t),(r,seq) in sorted(windows.items()):
        names = sorted(donors[k])
        sig = digest(seq+' '+' '.join(g+' '+donors[k][g] for g in names))
        meta = [k,t,r['contig'],r['start'],r['strand'],len(seq),len(windows),len(names),draws,sig]
        seed = int(digest(k+' '+t)[:8],16)
        for i in SHIFTS:
            pairs = []
            for g in names:
                s = donors[k][g]
                pairs.extend([s[12+i:48+i],s[48+i:84+i]])
            yield meta+[i],[draws if not i else 0,seed,seq,len(names),*pairs]


def scan(args):
    helper = args.scanner
    if not helper:
        root = Path(__file__).resolve().parent
        helper = next((p for p in (root/'tevox-host-scan',root.parent/'build/tevox-host-scan')
                       if p.is_file()),'tevox-host-scan')
    records = list(prepare(args.donors,args.windows,args.draws))
    required = 20*(len(records)//len(SHIFTS))-1
    if args.draws<required:
        print(f'Warning: this panel needs at least {required} draws to reach adjusted 0.05',
              file=sys.stderr)
    text = ''.join(' '.join(map(str,[i,*data]))+'\n' for i,(_,data) in enumerate(records))
    results = subprocess.check_output([helper],input=text,text=True).splitlines()
    if len(results)!=len(records):
        raise ValueError('incomplete scan')
    rows = []
    for i,((meta,_),result) in enumerate(zip(records,results)):
        k,*h = result.split()
        if k!=str(i) or len(h)!=len(HIT):
            raise ValueError('invalid scan format')
        rows.append([*meta,*h])
    write(args.output/'features.tsv',FIELDS,rows)


def assess(r,delta):
    p = (1+r['ge'])/(1+r['draws'])
    adjusted = min(1.,p*r['n_targets'])
    margin = r['score']-r['runner']
    offset = max(abs(r[x]-r['cut']) for x in ('left_peak','right_peak'))
    if r['supported']<2:
        code = 'WEAK_ARM'
    elif r['draws']+1 < 20*r['n_targets']:
        code = 'UNDERPOWERED'
    elif adjusted>.05:
        code = 'BACKGROUND'
    elif margin<8 or r['hi']-r['lo']>6:
        code = 'AMBIGUOUS'
    elif offset>6:
        code = 'ARM_DISAGREEMENT'
    elif delta>4:
        code = 'UNSTABLE'
    else:
        code = 'LOCAL_REVIEW'
    def project(x):
        return r['start']+(x if r['strand']=='+' else r['width']-x)
    bounds = sorted([project(r['lo']),project(r['hi'])])
    return [r['locus_id'],r['target'],r['contig'],r['strand'],project(r['cut']),*bounds,
            r['left_score'],r['right_score'],margin,offset,delta,f'{p:.9g}',f'{adjusted:.9g}',code]


def replay(out):
    panel = defaultdict(dict)
    for r in table(out/'features.tsv',FIELDS):
        for c in 'start width n_targets n_species draws shift'.split()+HIT:
            r[c] = int(r[c])
        group = panel[r['locus_id'],r['target']]
        i = r['shift']
        if (i not in SHIFTS or i in group or not 99<=r['draws']<=9999 or
                not 0<=r['ge']<=(0 if i else r['draws']) or r['strand'] not in ('+','-') or
                not 2<=r['n_species']<=32 or not 0<=r['supported']<=r['n_species'] or
                r['start']<0 or not 100<=r['width']<=20000 or not 36<=r['lo']<=r['cut']<=r['hi']<=r['width']-36 or
                not all(36<=r[c]<=r['width']-36 for c in ('left_peak','right_peak')) or
                not -288<=r['runner']<=r['score']<=288 or
                not all(-72<=r[c]<=72 for c in ('left_score','right_score')) or
                len(r['fingerprint'])!=64 or set(r['fingerprint'])-set('0123456789abcdef')):
            raise ValueError('invalid host evidence at '+r['locus_id'])
        group[i] = r
    if not panel or len({r["draws"] for g in panel.values() for r in g.values()}) != 1:
        raise ValueError("missing evidence or mixed numbers of draws")
    rows = []
    for key,g in sorted(panel.items()):
        if (set(g)!=set(SHIFTS) or len({tuple(r[c] for c in META) for r in g.values()})!=1
                or g[0]['n_targets']!=len(panel)):
            raise ValueError('inconsistent host panel at '+key[0])
        delta = max(abs(g[i]['cut']-g[0]['cut']-i) for i in SHIFTS)
        rows.append(assess(g[0],delta))
    write(out/'summary.tsv',REPORT,rows)
    return Counter(r[-1] for r in rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--version',action='version',version='%(prog)s '+VERSION)
    p.add_argument('--donors',type=Path,help='TSV with '+' '.join(DONORS))
    p.add_argument('--windows',type=Path,help='TSV with '+' '.join(WINDOWS))
    p.add_argument('--draws',type=int,help='99..9999 complete block shuffles, default 499')
    p.add_argument('--scanner',type=Path)
    p.add_argument('--replay',type=Path)
    p.add_argument('--output',type=Path,required=True)
    args = p.parse_args()
    if args.replay:
        if any(x is not None for x in (args.draws,args.scanner,args.donors,args.windows)):
            p.error('use replay with output alone')
    else:
        args.draws = 499 if args.draws is None else args.draws
        if not args.donors or not args.windows or not 99<=args.draws<=9999:
            p.error('need valid --donors, --windows and --draws')
    try:
        args.output.mkdir(parents=True)
        if args.replay:
            shutil.copyfile(args.replay/'features.tsv',args.output/'features.tsv')
        else:
            scan(args)
        print('Host localization only.',dict(replay(args.output)))
    except (ValueError,OSError,subprocess.CalledProcessError) as e:
        p.error(str(e))


if __name__=='__main__':
    main()
