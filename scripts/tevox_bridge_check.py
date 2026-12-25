#!/usr/bin/env python3
"""Verify distant placements by returning disjoint flanks to sources and intermediates."""
import argparse
from collections import defaultdict,Counter
import csv
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import tevox_reciprocal as ret
from tevox_windows import audit

VERSION = '0.5.0-alpha.22'


def write(path,columns,rows):
    with path.open('w',newline='') as stream:
        w = csv.writer(stream,delimiter='\t',lineterminator='\n')
        w.writerow(columns.split())
        w.writerows(rows)


def load(args):
    points,targets = ret.prepare(args.templates,args.calls)
    inner = defaultdict(set)
    for lid,g in points:
        inner[lid].add(g)
    forbidden = {g for _,g in points}|{g for _,g in targets}
    if args.bridges:
        for r in ret.records(args.bridges,external=True):
            if r.get('intermediates','.')!='.' or r.get('method') in ('MIXED','BRIDGE'):
                raise ValueError('nested or circular intermediate')
            lid,g = r['locus_id'],r['genome_id']
            key = lid,g
            parents = r['sources'].split(',')
            if (g in forbidden or key in points or len(set(parents))<2 or
                    len(parents)!=len(set(parents)) or not set(parents)<=inner[lid] or
                    r['state']!=('F' if int(r['end'])>int(r['start']) else 'J')):
                raise ValueError(f'bad intermediate at {lid}/{g}')
            points[key] = r
    events,groups = {},{}
    for i,(lid,g) in enumerate(sorted(targets)):
        r = targets[lid,g]
        ident = f'Q{i:07d}'
        via = r.get('intermediates','.')
        mids = [] if via=='.' else via.split(',')
        if r.get('method') in ('MIXED','BRIDGE') and not mids:
            raise ValueError('missing bridge provenance')
        declared = set(r['sources'].split(','))
        if (len(mids)!=len(set(mids)) or set(mids)&inner[lid]
                or any((lid,m) not in points for m in mids)):
            raise ValueError(f'invalid or missing intermediate for {lid}/{g}, check --bridges')
        for m in mids:
            if not set(points[lid,m]['sources'].split(','))<=declared:
                raise ValueError('intermediate provenance differs from input call')
        groups[ident] = declared,inner[lid],set(mids)
        events[ident] = r
    return points,events,groups


def status(values,minimum):
    totals = Counter(values)
    if totals['CONFLICT']:
        return 'CONFLICT'
    return 'SUPPORTED' if totals['MATCH']>=minimum else 'UNRESOLVED'


def verify(args,out):
    points,events,groups = load(args)
    index = []
    sources = set()
    for q,r in events.items():
        for g in sorted(set.union(*groups[q])):
            p = points[r['locus_id'],g]
            sources.add(g)
            index.append([q,r['locus_id'],r['genome_id'],r['contig'],r['start'],r['end'],r['strand'],
                          g,p['contig'],p['start'],p['end'],p['strand'],
                          'declared' if g in groups[q][0] else 'inner' if g in groups[q][1] else 'bridge'])
    write(out/'index.tsv','query locus_id genome_id contig start end strand ref ref_contig ref_start ref_end ref_strand role',index)
    if args.replay:
        if (args.replay/'index.tsv').read_bytes()!=(out/'index.tsv').read_bytes():
            raise ValueError('replay reference, source or target mismatch')
    else:
        names = [v.partition('=') for v in args.fasta]
        if len({Path(p).resolve() for _,_,p in names})!=len(names):
            raise ValueError('one FASTA cannot represent multiple assemblies')
        ret.generate(args,events,sources,out)
    scores = {}
    tracks,windows,flanks = [],[],[]
    for g in sorted(sources):
        paf = defaultdict(list)
        with ((args.replay or out)/(g+'.paf')).open() as f:
            for h in csv.reader(f,delimiter='\t'):
                if len(h)<12 or h[0][:-2] not in events or h[0][-2:] not in ('.L','.R'):
                    raise ValueError('unexpected query in return PAF')
                paf[h[0]].append(h)
        for q,r in events.items():
            if g not in groups[q][1] and g not in groups[q][2]:
                continue
            scores[q,g],sides,parts,_ = audit(paf,q,r,points[r['locus_id'],g])
            tracks.append((q,g,*scores[q,g]))
            windows.extend((q,g,k,*v) for k,v in parts.items())
            flanks.extend((q,g,k,*v) for k,v in sides.items())
    accepted,report = [],[]
    levels = ('path','three','four')
    pick = levels.index(args.level)
    for q,r in events.items():
        checks = []
        for n in range(3):
            per_group = [status((scores[q,g][n] for g in ids),1 if i==2 else 2)
                         for i,ids in enumerate(groups[q]) if ids]
            checks.append('CONFLICT' if 'CONFLICT' in per_group else
                          'SUPPORTED' if set(per_group)=={'SUPPORTED'} else 'UNRESOLVED')
        keep = checks[pick]=='SUPPORTED'
        if keep:
            accepted.append(r)
        report.append((q,r['locus_id'],r['genome_id'],r['state'],*checks,args.level,int(keep)))
    write(out/'tracks.tsv','query ref paired three four matched_windows unordered nearby_conflict',tracks)
    write(out/'windows.tsv','query ref window status hit matches columns mapq displacement competitors',windows)
    write(out/'flanks.tsv','query ref side status hit displacement',flanks)
    write(out/'audit.tsv','query locus_id genome_id state path three four level accepted',report)
    with args.calls.open() as f, (out/'calls.tsv').open('w',newline='') as target:
        cols = next(csv.reader(f,delimiter='\t'))
        writer = csv.DictWriter(target,fieldnames=cols,delimiter='\t',lineterminator='\n')
        writer.writeheader()
        writer.writerows(accepted)
    print(f'{args.level}: {len(accepted)} supported of {len(events)} candidates')


def main():
    p = argparse.ArgumentParser(prog='tevox-bridge-check',description=__doc__)
    p.add_argument('--version',action='version',version='%(prog)s '+VERSION)
    p.add_argument('--templates',action='append',required=True,type=Path)
    p.add_argument('--calls',required=True,type=Path,help='candidate calls.tsv from tevox-bridge')
    p.add_argument('--bridges',type=Path,help='first-leg intermediate calls.tsv')
    p.add_argument('--level',choices=['path','three','four'],default='path',
                   help='bilateral return (default) or require 3/4 ordered half-windows')
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument('--fasta',action='append',metavar='GENOME=FASTA')
    source.add_argument('--replay',type=Path,help='prior return PAF directory with index.tsv')
    p.add_argument('--jobs',type=int,default=1)
    p.add_argument('--output',type=Path,required=True)
    args = p.parse_args()
    if args.jobs<1 or args.output.exists():
        p.error('use positive jobs and a new output directory')
    try:
        args.output.parent.mkdir(parents=True,exist_ok=True)
        with TemporaryDirectory(dir=args.output.parent) as tmp:
            stage = Path(tmp)/'check'
            stage.mkdir()
            verify(args,stage)
            stage.rename(args.output)
    except (OSError,KeyError,ValueError,TypeError,csv.Error,subprocess.CalledProcessError) as exc:
        p.error(str(exc))


if __name__=='__main__':
    main()
