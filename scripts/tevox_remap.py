#!/usr/bin/env python3
"""Validate candidate intervals between two assemblies using reciprocal, body-blind flanks."""
import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
import re
import subprocess
from typing import NamedTuple

from tevox_orthology import digest, edit_distance, sequences


VERSION = '0.5.0-alpha.21'
FLANK = 1200
OPTIONS = '-x asm5 -k15 -w7 -p0.5 -N20 -s60 -m50 -c --eqx'.split()
BAD = re.compile(b'[^ACGT]')


class Region(NamedTuple):
    contig: str
    start: int
    end: int
    strand: str = '+'


def bed(path, assembly):
    intervals = {}
    for line in path.read_text().splitlines():
        if not line.strip() or line.startswith('#'):
            continue
        c, x, y, name, *_ = line.split('\t')
        a, b = int(x), int(y)
        if (not re.fullmatch(r'[A-Za-z0-9_.:-]+', name) or name in intervals or
                c not in assembly or not 0 <= a < b <= len(assembly[c]) or b-a > 10000):
            raise ValueError(f'invalid or duplicate interval {name}')
        intervals[name] = Region(c, a, b)
    if not intervals:
        raise ValueError('no intervals')
    return intervals


def anchors(assembly, intervals, output):
    """Write two queries per usable region. Leave the entire interior out."""
    with output.open('xb') as f:
        for i, r in enumerate(intervals.values()):
            c, a, b, _ = r
            seq = assembly[c]
            if a < FLANK or b+FLANK > len(seq):
                continue
            for side, chunk in [('L', seq[a-FLANK:a]), ('R', seq[b:b+FLANK])]:
                if not BAD.search(chunk):
                    f.write(f'>q{i}{side}\n'.encode()+chunk+b'\n')


def boundary(rows, left):
    valid = []
    for p in rows:
        size, x, y = map(int, p[1:4])
        matches, span = int(p[9]), int(p[10])
        clip = size-y if left else x
        if size != FLANK or y-x < .80*size or clip > 8 or not span or matches < .90*span:
            continue
        high = left == (p[4] == '+')
        pos = int(p[8])+clip if high else int(p[7])-clip
        valid.append((matches, p[5], pos, p[4], int(p[11]), 'tp:A:P' in p[12:]))
    if not valid:
        return None, 'NO_ANCHOR'
    best, c, pos, sign, mq, primary = max(valid)
    if (not primary or not 30 <= mq <= 254 or any(
            n >= .95*best and ((chrom,s) != (c,sign) or abs(p-pos) > 10)
            for n,chrom,p,s,_,_ in valid)):
        return None, 'AMBIGUOUS'
    return (c,pos,sign), 'OK'


def project(rows, i):
    endpoints = [boundary(rows.get(f'q{i}{k}', []), k=='L') for k in 'LR']
    if any(not hit for hit, reason in endpoints):
        return None, ','.join(k+'_'+reason for k,(hit,reason) in zip('LR',endpoints) if not hit)
    (c,x,s), (d,y,t) = (hit for hit, reason in endpoints)
    if (c,s) != (d,t):
        return None, 'DISCORDANT'
    if s == '-':
        x,y = y,x
    if x >= y:
        return None, 'NO_ORDERED_INTERVAL'
    return Region(c,x,y,s), 'OK'


def body(data, r):
    c,a,b,s = r
    if not 0 <= a < b <= len(data[c]):
        return b''
    seq = bytes(data[c][a:b])
    return seq if s == '+' else seq.translate(bytes.maketrans(b'ACGT', b'TGCA'))[::-1]


def check_body(source, target, old, new):
    n = old.end-old.start
    if not .8*n <= new.end-new.start <= 1.2*n:
        return '.', 'LENGTH'
    a,b = body(source,old),body(target,new)
    if not a or not b or BAD.search(a) or BAD.search(b):
        return '.', 'GAP'
    identity = 1-edit_distance(a,b)/max(len(a),len(b))
    return f'{identity:.5f}', 'OK' if identity >= .8 else 'BODY'


def read_hits(path):
    hits = defaultdict(list)
    with path.open() as f:
        for p in csv.reader(f,delimiter='\t'):
            hits[p[0]].append(p)
    return hits


def align(args, genome, intervals, target, label):
    query = args.output/(label+'.fa')
    anchors(genome, intervals, query)
    paf = args.output/(label+'.paf')
    with paf.open('xb') as out, (args.output/'tools.log').open('ab') as log:
        if query.stat().st_size:
            subprocess.run([args.minimap2, *OPTIONS, '-t',str(args.threads), str(target.resolve()),
                            str(query.resolve())], stdout=out, stderr=log, check=True)
    return read_hits(paf)


def roundtrip(original, mapped, reverted):
    if (original.contig != reverted.contig or mapped.strand != reverted.strand or
            max(abs(original.start-reverted.start),abs(original.end-reverted.end)) > 10):
        return 'ROUNDTRIP'
    return 'PASS'


def run(args):
    if args.threads < 1:
        raise ValueError('threads must be positive')
    out = args.output
    paths = [args.source, args.target, args.bed]
    hashes = {str(p.resolve()): digest(p) for p in paths}
    source, target = sequences(args.source),sequences(args.target)
    intervals = bed(args.bed,source)
    out.mkdir(parents=True)
    forward = align(args, source, intervals, args.target, 'forward')
    qualified, records = {}, {}
    for i,(name,r) in enumerate(intervals.items()):
        hit,reason = project(forward,i)
        identity = '.'
        if hit:
            identity,reason = check_body(source,target,r,hit)
            if reason == 'OK':
                qualified[name] = hit
        records[name] = [*(hit or ['.']*4), identity, '.', '.', '.', '.', reason]
    reverse = align(args,target,qualified,args.source,'reverse')
    for i,(name,mapped) in enumerate(qualified.items()):
        hit,reason = project(reverse,i)
        if hit:
            records[name][-5:] = [*hit,roundtrip(intervals[name],mapped,hit)]
        else:
            records[name][-1] = 'RETURN_'+reason
    if any(digest(Path(k)) != v for k,v in hashes.items()):
        raise ValueError('input changed during remapping')
    with (out/'audit.tsv').open('x', newline='') as f, (out/'accepted.fa').open('xb') as fa:
        write = csv.writer(f,delimiter='\t',lineterminator='\n').writerow
        write('locus_id source_contig source_start source_end contig start end strand identity '
              'back_contig back_start back_end back_strand status'.split())
        for name,r in intervals.items():
            write([name,*r[:3],*records[name]])
            if records[name][-1] == 'PASS':
                fa.write(b'>'+name.encode()+b'\n'+body(target,qualified[name])+b'\n')
    report = dict(version=VERSION, inputs=hashes, options=OPTIONS, flank=FLANK,
                  counts=Counter(r[-1] for r in records.values()),
                  outputs={f.name:digest(f) for f in out.iterdir()})
    (out/'run.json').write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(report['counts'])


def main():
    p = argparse.ArgumentParser(prog='tevox-remap',description=__doc__)
    p.add_argument('--version', action='version', version='%(prog)s '+VERSION)
    for name in ['source','target','bed','output']:
        p.add_argument('--'+name, type=Path, required=True)
    p.add_argument('--minimap2',default='minimap2')
    p.add_argument('--threads',type=int,default=2)
    args = p.parse_args()
    try:
        run(args)
    except (OSError,ValueError,KeyError,IndexError,subprocess.CalledProcessError) as exc:
        p.error(str(exc))


if __name__ == '__main__':
    main()
