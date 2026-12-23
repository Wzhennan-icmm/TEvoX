"""Build independent input panels, then score completed ingroup topologies."""
import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[2]/'scripts'), str(HERE.parent/'ancient')]
from contrast import nearby
from crossings import OUT, read
from indels import TAXA
import tevox_joint as joint

INNER = tuple(g for g in TAXA if g != OUT)


def records(path):
    with path.open() as stream:
        yield from csv.DictReader(stream, delimiter='\t')


def insertions(folder):
    data = defaultdict(dict)
    for row in records(folder/'evidence.tsv'):
        lid = row['locus_id']
        for loc in row['positions'].split(','):
            g,c,a,b = re.fullmatch(r'([^/]+)/(.+):(\d+)-(\d+)',loc).groups()
            if g in INNER and row[g] in '01':
                data[lid][g] = dict(contig=c,start=a,end=b,allele=row[g])
    previous = json.loads((folder/'families.json').read_text())
    families = {}
    for family,ids in previous['families'].items():
        for lid in ids:
            if lid in families:
                raise ValueError('duplicate family assignment for '+lid)
            families[lid] = family
    if set(data) != set(families) or {'DNAREP1_DM','TART_DV'} & set(families.values()):
        raise ValueError('double-exclusion checks failed')
    return data, families


def prepare(args):
    base, work, root = args.baseline, args.data, args.output
    groups = joint.labels(HERE/'groups.tsv',['genome_id','group_id'])
    new = read([work/'locate-distal/calls.tsv'])
    original = read([base/'project-final/calls.tsv'])
    old_match = read([base/'project-final/matching.tsv'])
    local = read([work/'locate/calls.tsv'])
    reciprocal = read([work/'reciprocal/calls.tsv']) if args.reciprocal else {}
    short = read([base/'short/calls.tsv'])
    long = read([base/'indels/calls.tsv'])
    veto = read([base/'short/veto.tsv'])
    te, families = insertions(base/'dual/combined')
    for calls in (short, long, veto):
        for points in calls.values():
            if OUT in points:
                raise ValueError('expected missing old outgroup for discovery sites')
            for row in points.values():
                row['allele'] = str(int(row['end'] != row['start']))
    old = nearby(short, 'candidates.tsv')
    strict = {k:v for k,v in veto.items() if k not in old}
    complete = {k:v for k,v in short.items() if set(v) == set(INNER)}
    coarse = dict(groups,takahashii='suzukii')
    component = {g:g for g in groups}
    panels = [
        ('old_cross',short,original,groups,2),
        ('old_native',short,old_match,groups,2),
        ('fixed_cross',short,read([work/'locate-fixed/calls.tsv']),groups,2),
        ('fixed_native',short,read([work/'locate-fixed/matching.tsv']),groups,2),
        ('fixed_strict',strict,read([work/'locate-fixed/calls.tsv']),groups,2),
        ('local',short,local,groups,2),
        ('distal',short,new,groups,2),
        ('distal_individual',short,new,component,2),
        ('distal_coarse',short,new,coarse,2),
        ('distal_three',short,new,groups,3),
        ('distal_complete',complete,new,groups,2),
        ('distal_veto',veto,new,groups,2),
        ('distal_strict',strict,new,groups,2),
        ('old_strict',strict,original,groups,2),
        ('distal_long',long,new,groups,2),
        ('distal_wide',short,new,groups,2),
        ('te',te,read([work/'te/calls.tsv']),groups,2),
        ('te_prior',te,read([work/'te/with_prior.tsv']),groups,2),
        ('te_strong',te,read([work/'te/strong.tsv']),groups,2)]
    if args.reciprocal:
        both = defaultdict(dict)
        for lid, points in reciprocal.items():
            for g,row in points.items():
                if g in new.get(lid,{}):
                    if new[lid][g] != row:
                        raise ValueError('reciprocal and distal records disagree')
                    both[lid][g] = row
        # Exploratory stress tests. Preserve any competing well-supported
        # local state as a veto, even when it failed the distal filters.
        unanimous = {k:v for k,v in strict.items()
                     if len({r['state'] for r in local.get(k,{}).values()}) <= 1}
        distant = {k:v for k,v in short.items() if OUT in both.get(k,{})}
        panels.extend([('both_unanimous',unanimous,both,groups,2),
                       ('both_ananassae',distant,both,groups,2),
                       ('both_strict_three',strict,both,groups,3),
                       ('reciprocal',short,reciprocal,groups,2),
                       ('both_checks',short,both,groups,2),
                       ('both_strict',strict,both,groups,2),
                       ('both_three',short,both,groups,3),
                       ('both_long',long,both,groups,2)])
    root.mkdir(parents=True)
    for tag, loci, observations, mapping, minimum in panels:
        folder = root/tag
        folder.mkdir()
        all_ids = [*INNER,*sorted(mapping)]
        joint.write(folder/'outgroups.tsv',['genome_id','group_id'],sorted(mapping.items()))
        matrix, positions, dropped = [], [], []
        prior = nearby(loci,'priority.tsv')
        for lid, ingroup in sorted(loci.items()):
            calls = {}
            for g,r in sorted({**ingroup,**observations.get(lid,{})}.items()):
                if g in mapping:
                    calls[g] = {'F':'1','J':'0'}[r['state']]
                else:
                    calls[g] = r['allele']
                positions.append((lid,g,r['contig'],r['start'],r['end']))
                if g == 'dm6':
                    dropped.append((lid,'arm_'+r['contig']))
            if lid in prior:
                dropped.append((lid,'priority14'))
            matrix.append((lid,*(calls.get(g,'?') for g in all_ids)))
        joint.write(folder/'matrix.tsv',['locus_id',*all_ids],matrix)
        joint.write(folder/'positions.tsv',['locus_id','genome_id','contig','start','end'],positions)
        joint.write(folder/'drops.tsv',['locus_id','drop_id'],dropped)
        if loci is te:
            joint.write(folder/'families.tsv',['locus_id','family'],sorted(families.items()))
        mode = 'insertion' if loci is te else 'indel'
        params = dict(mode=mode, min_groups=minimum, block_bp=500000 if tag.endswith('wide') else 50000,
                      seed=41, bootstrap=2000,min_support=70.)
        (folder/'parameters.json').write_text(json.dumps(params,indent=2)+'\n')


def evaluate(root, output):
    output.mkdir(parents=True,exist_ok=True)
    for folder in sorted(root.iterdir()):
        if not (folder/'parameters.json').is_file():
            continue
        params = json.loads((folder/'parameters.json').read_text())
        data = joint.run(argparse.Namespace(**params, matrix=folder/'matrix.tsv',
            outgroups=folder/'outgroups.tsv', positions=folder/'positions.tsv', drops=folder/'drops.tsv',
            families=folder/'families.tsv' if params['mode']=='insertion' else None,
            output=output/folder.name))
        print(folder.name,data['stats']['filtering'],flush=True)


def assess(output):
    # Only this scoring step sees the target branch or reference topology.
    focal = 'droEre1,droYak2'
    expected = {focal, 'droSec1,droSim1', 'dm6,droSec1,droSim1'}
    rows, members, deletes = [], [], []
    for folder in sorted(output.iterdir()):
        if not (folder/'summary.json').is_file():
            continue
        res = json.loads((folder/'summary.json').read_text())
        state = res['stats']
        r = res['clades'][focal]
        tree = {k for k, v in res['clades'].items() if v['retained']}
        audit = {row['locus_id']:row for row in records(folder/'loci.tsv')}
        rows.append([folder.name, state['loci'],state['filtering'].get('conflict',0),
                     state['compatible'],state['optima'],len(r['unique_ids']),r['blocks'],
                     *(round(r['pct'][i],3) for i in ('loci','blocks')),
                     len(r['failed_deletions']),int(r['retained']),
                     len(tree & expected),len(tree-expected), (folder/'ingroup.nwk').read_text().strip()])
        for lid in r['unique_ids']:
            call = audit[lid]
            long_ancestral = call['one_groups'] != '.'
            members.append((folder.name,lid,call['block_id'],call['derived_pattern'],
                            '1>0' if long_ancestral else '0>1',
                            call['one_groups'] if long_ancestral else call['zero_groups']))
        for tag, info in res['deletions'].items():
            deletes.append((folder.name,tag,info['loci'],info['optima'],info['unique'].get(focal,0)))
    joint.write(output/'scores.tsv',['panel','used','conflict','compatible','optima','unique','blocks',
        'locus_pct','block_pct','failed_deletions','stable','matched','extra','newick'],rows)
    joint.write(output/'supporting.tsv',['panel','locus_id','block_id','derived_pattern','transition','groups'],members)
    joint.write(output/'deletions.tsv',['panel','drop','used','optima','unique'],deletes)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--baseline',type=Path)
    p.add_argument('--data',type=Path)
    p.add_argument('--replay',type=Path)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--reciprocal',action='store_true')
    args = p.parse_args()
    if not args.replay:
        if not args.baseline or not args.data:
            p.error('need --baseline and --data or --replay')
        prepare(args)
    evaluate(args.replay or args.output,args.output/'fits')
    assess(args.output/'fits')
