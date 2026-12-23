#!/usr/bin/env python3
"""Audit every far-outgroup projection with one physical return per distinct locus placement."""
import argparse
from collections import defaultdict,Counter
import csv
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from return_windows import audit,ret

TARGETS = ('droAna2','elegans')
KEYS = 'locus_id genome_id contig start end strand'.split()
FIELDS = KEYS+'state sources strong mask'.split()


def load(path):
    with path.open() as f:
        yield from csv.DictReader(f,delimiter='\t')


def write(path,fields,rows):
    with path.open('w') as f:
        w = csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(fields.split() if isinstance(fields,str) else fields)
        w.writerows(rows)


def panel(paths):
    by_locus = defaultdict(dict)
    for path in paths:
        for r in ret.records(path):
            label,g=r['locus_id'],r['genome_id']
            if g in by_locus[label]:
                raise ValueError('duplicate template '+label+' '+g)
            by_locus[label][g]=r
    return by_locus


def signature(r):
    return tuple(r[k] for k in KEYS)


def group(r,key):
    return [] if r.get(key,'.')=='.' else r[key].split(',')


def disagreement(a,b):
    return a['state']!=b['state'] or a['strand']!=b['strand'] or a['contig']!=b['contig'] or any(
        abs(int(a[k])-int(b[k]))>8 for k in ['start','end'])


def inputs(args):
    v=args.baseline
    original=panel([v/'baseline'/p/'calls.tsv' for p in ('short','indels')])
    intermediates=panel([args.bridges])
    variants=defaultdict(dict)
    events={}
    active=defaultdict(set)
    for label,path in [('alpha11',v/'locate-distal/calls.tsv')]+args.calls:
        if label in variants or not re.fullmatch(r'[A-Za-z0-9_.-]+',label):
            raise ValueError('duplicate or malformed method '+label)
        variants[label]={}
        for r in ret.records(path,external=True):
            k,g=r['locus_id'],r['genome_id']
            if g not in TARGETS:
                continue
            a=group(r,'sources')
            b=group(r,'intermediates')
            if ((k,g) in variants[label] or len(a)<2 or r['state']!=('J' if int(r['start'])==int(r['end']) else 'F')
                or len(a)!=len(set(a)) or len(b)!=len(set(b)) or not set(a)<=original[k].keys()
                or not set(b)<=intermediates[k].keys() or set(a)&set(b) or g in a+b):
                raise ValueError('inconsistent call '+label+' '+g+' '+k)
            variants[label][k,g]=r
            sig=signature(r)
            events[sig]=r
            active[sig].update(list(original[k])+b)
    queries={key:f'R{i:07d}' for i,key in enumerate(sorted(events))}
    names={queries[sig]:dict(r,sources=','.join(sorted(active[sig]))) for sig,r in events.items()}
    write(args.output/'queries.tsv',['query',*KEYS,'sources'],
          ([q,*signature(r),r['sources']] for q,r in sorted(names.items())))
    return original,intermediates,variants,queries,names


def gather(args,events,originals,bridges):
    v=args.baseline/'reciprocal'
    prior={signature(r):r['query'] for r in load(v/'queries.tsv')}
    reused={prior[signature(r)]:q for q,r in events.items() if signature(r) in prior}
    write(args.output/'reuse.tsv','alpha11_query query',sorted(reused.items()))
    if args.replay:
        for k in ('queries.tsv','reuse.tsv'):
            if (args.replay/k).read_bytes()!=(args.output/k).read_bytes():
                raise ValueError('replay mismatch')
        return args.replay
    fasta = [f'{s}={args.fly}/{s}.fa' for s in sorted(originals | {'droAna2'})]
    fasta += [f'{s}={args.refs}/{s}.fa.gz' for s in sorted(bridges | {'elegans'})]
    new={q:r for q,r in events.items() if signature(r) not in prior}
    via={q:r for q,r in events.items() if set(group(r,'sources')) & bridges}
    def map_new(batch,sources,out):
        if batch and sources:
            opts=argparse.Namespace(fasta=fasta,jobs=1)
            ret.generate(opts,batch,sources,out)
    with TemporaryDirectory(dir=args.output) as tmp:
        d=Path(tmp)
        map_new(new,originals,d)
        for g in sorted(originals):
            filename=g+'.paf'
            with (args.output/filename).open('w') as out:
                with (v/filename).open() as source:
                    for line in source:
                        name,rest=line.split('\t',1)
                        if name[:-2] in reused:
                            out.write(reused[name[:-2]]+name[-2:]+'\t'+rest)
                if new:
                    with (d/filename).open() as source:
                        for line in source:
                            out.write(line)
                    (d/(g+'.log')).rename(args.output/(g+'.log'))
    map_new(via,bridges,args.output)
    return args.output


def checks(args,events,original,intermediates):
    genomes=set(g for r in events.values() for g in group(r,'sources'))
    inner=genomes & set(g for row in original.values() for g in row)
    folder=gather(args,events,inner,genomes-inner)
    stats={}
    anchors,windows,candidates=[],[],[]
    for g in sorted(genomes):
        paf=defaultdict(list)
        with (folder/(g+'.paf')).open() as f:
            for hit in csv.reader(f,delimiter='\t'):
                if hit[0][:-2] not in events or hit[0][-2:] not in ('.L','.R'):
                    raise ValueError('unexpected query '+hit[0])
                paf[hit[0]].append(hit)
        for q,r in sorted(events.items()):
            if g not in group(r,'sources'):
                continue
            source=(original if g in inner else intermediates)[r['locus_id']][g]
            result,full,parts,near=audit(paf,q,r,source)
            stats[q,g]=result
            anchors.extend((q,g,k,*v) for k,v in full.items())
            windows.extend((q,g,k,*v) for k,v in parts.items())
            candidates.extend((q,g,h[0][-1],*h[2:12]) for h in near)
    write(args.output/'anchors.tsv','query source side status hit displacement',anchors)
    write(args.output/'windows.tsv','query source piece status hit matches columns mapq displacement competitors',windows)
    write(args.output/'competitors.tsv','query source side qstart qend strand contig size start end matches columns mapq',candidates)
    write(args.output/'tracks.tsv','query source paired three four matched_windows unordered nearby_conflict',
          ((q,g,*v) for (q,g),v in sorted(stats.items())))
    return stats


def classify(values,minimum=2):
    tally=Counter(values)
    return 'CONFLICT' if tally['CONFLICT'] else 'SUPPORTED' if tally['MATCH']>=minimum else 'UNRESOLVED'


def report(args,original,variants,queries,stats):
    base=variants['alpha11']
    prior={(r['locus_id'],r['genome_id']):r['result'] for r in load(args.baseline/'reciprocal/loci.tsv')}
    rows,details=[],[]
    scores=defaultdict(dict)
    for label,calls in variants.items():
        for (k,g),r in sorted(calls.items()):
            q=queries[signature(r)]
            inner=sorted(original[k])
            declared=group(r,'sources')
            via=group(r,'intermediates')
            def evaluate(ids,i):
                return [stats[q,s][i] for s in ids]
            declared_result=classify(evaluate(declared,0))
            if label=='alpha11' and prior[k,g]!=declared_result:
                raise ValueError('alpha.11 reference reproduction mismatch '+k)
            checked=classify(evaluate(inner,0))
            path=classify(evaluate(via,0),1) if via else 'NA'
            compare='NEW' if (k,g) not in base else ('CONFLICT' if disagreement(base[k,g],r) else 'SAME')
            def strict(i):
                values = [classify(evaluate(declared,i)),classify(evaluate(inner,i))]
                if via:
                    values.append(classify(evaluate(via,i),1))
                if compare=='CONFLICT' or 'CONFLICT' in values:
                    return 'CONFLICT'
                return 'SUPPORTED' if set(values)=={'SUPPORTED'} else 'UNRESOLVED'
            outcomes=declared_result,checked,strict(0),strict(1),strict(2)
            scores[label][k,g]=outcomes
            rows.append((label,k,g,q,r['state'],compare,','.join(declared) or '.',','.join(via) or '.',
                         outcomes[0],outcomes[1],path,*outcomes[2:]))
        for i,name in enumerate(['declared','all','path','three','four']):
            for g in TARGETS:
                for panel in ('S','G'):
                    ids={p for p in calls if p[1]==g and p[0].startswith(panel)}
                    accepted={p for p in ids if scores[label][p][i]=='SUPPORTED'}
                    previous={p for p in base if p[1]==g and p[0].startswith(panel)
                              and scores['alpha11'][p][i]=='SUPPORTED'}
                    conflicts=sum(scores[label][p][i]=='CONFLICT' for p in ids)
                    joined=sum(calls[p]['state']=='J' for p in accepted)
                    details.append((label,g,panel,name,len(ids),len(accepted),joined,len(accepted)-joined,
                        conflicts,len(ids)-conflicts-len(accepted),len(accepted&previous),
                        len(accepted-previous),len(previous-accepted),
                        sum(disagreement(calls[p],base[p]) for p in ids & base.keys())))
            columns=list(next(iter(calls.values()))) if calls else FIELDS
            write(args.output/(label+'.'+name+'.tsv'),columns,
                  ([r[field] for field in columns] for p,r in sorted(calls.items())
                   if scores[label][p][i]=='SUPPORTED'))
    write(args.output/'loci.tsv','method locus_id genome_id query state comparison sources intermediates declared all bridge path three four',rows)
    write(args.output/'summary.tsv','method target panel rule called supported J F conflict unresolved common gained lost forward_discordant',details)


def run(args):
    args.output.mkdir(parents=True)
    original,mid,variants,queries,events=inputs(args)
    stats=checks(args,events,original,mid)
    report(args,original,variants,queries,stats)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for field in ('baseline','bridges','fly','refs','replay','output'):
        p.add_argument('--'+field,type=Path,required=field in ['baseline','bridges','output'])
    p.add_argument('--calls',action='append',default=[],metavar='LABEL=CALLS')
    args=p.parse_args()
    args.calls=[(v.split('=',1)[0],Path(v.split('=',1)[1])) for v in args.calls]
    if not args.replay and not (args.fly and args.refs):
        p.error('need --fly and --refs or --replay')
    run(args)
