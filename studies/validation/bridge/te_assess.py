"""Independently assess TE carrier and empirical empty-reference bridges."""
import argparse
from collections import Counter, defaultdict
import csv
from itertools import combinations
from pathlib import Path
from statistics import median_low

from te_map import CARRIERS, NEAR, RELATIVES, INGROUP, TARGETS, records, retained, coordinates, seqs
from te_score import project, resolve, reverse, write, HIT, BLOCK
from tevox_orthology import edit_distance


def projection(folder, g, rows):
    far, near = project(folder,g,None)
    for lid, source in rows:
        rec = resolve(near[lid,source],far,lid,source,None)
        rec['target'] = g
        yield rec


def orient(folders):
    sides = defaultdict(dict)
    for folder in folders:
        for name, seq in seqs(folder/'templates.fa').items():
            lid, g, mode = name.split('.')
            if mode == 'join':
                if g in sides[lid]:
                    raise ValueError('duplicate source')
                sides[lid][g] = bytes(seq)
    for lid, alleles in sorted(sides.items()):
        for a,b in combinations(sorted(alleles),2):
            x,y = alleles[a],alleles[b]
            if not x or len(x)!=len(y):
                raise ValueError('bad sequence')
            same = edit_distance(x,y)
            opposite = edit_distance(x,reverse(y))
            sign = '+' if same+len(x)*.05<=opposite else '-' if opposite+len(x)*.05<=same else '?'
            yield dict(locus_id=lid,a=a,b=b,same=same,opposite=opposite,relative=sign)


def masks(folder):
    result = defaultdict(list)
    for g in ['droAna2',*NEAR]:
        with (folder/(g+'.bed')).open() as f:
            for c,a,b,*rest in csv.reader(f,delimiter='\t'):
                result[g,c].append((int(a),int(b)))
    return result


def consistent(a,b,orientation):
    if a['mode']!=b['mode'] or a['contig']!=b['contig']:
        return False
    if any(abs(a[k]-b[k])>25 for k in ('start','end')):
        return False
    key = (a['locus_id'],*sorted([a['source'],b['source']]))
    sign = '+' if a['strand']==b['strand'] else '-'
    return orientation[key]==sign


def assess(evidence, orientation, annotations, carriers, annotated, need, known=None):
    if any(r['status'] in BLOCK for r in evidence):
        return 'VETO_COMPETITOR_OR_CONFLICT'
    near = [r for r in evidence if r['status'] in ('PASS','DISTAL_MISSING')]
    if known and any(r['mode']!='join' or r['contig']!=known[0] or
                     max(abs(r['start']-known[1]),abs(r['end']-known[2]))>25 for r in near):
        return 'HISTORICAL_CONFLICT'
    if any(not consistent(a,b,orientation) for a,b in combinations(near,2)):
        return 'SOURCE_CONFLICT'
    hits = [r for r in near if r['status']=='PASS']
    original = {r['source'] for r in hits if r['source'] in carriers}
    via = {r['source'] for r in hits if r['source'] not in carriers}
    if not original:
        return 'NO_CARRIER'
    if hits[0]['mode']=='full':
        return 'FULL_PAIR' if len(original)>=2 else 'FULL_ONE'
    for r in hits:
        if any(r['start']-1<b and r['end']+1>a for a,b in annotations[r['target'],r['contig']]):
            return 'ANNOTATION_CONFLICT'
    if not original & annotated:
        return 'NO_ANNOTATED_CARRIER'
    if len(original)<need:
        return 'ONLY_ONE_CARRIER'
    if not via:
        return 'NO_BRIDGE'
    return 'JOIN'


def toset(values):
    return ','.join(sorted(set(values))) or '.'


def decide(rows, roles, annotations, orientation, historical, need):
    for (lid,target),evidence in rows.items():
        carriers, annotated = roles[lid]
        status = assess(evidence, orientation, annotations, carriers, annotated, need, historical.get((lid,target)))
        hits = [r for r in evidence if r['status']=='PASS']
        anchor = hits[0] if hits and status in ('FULL_PAIR','FULL_ONE','JOIN','NO_BRIDGE') else None
        yield dict(locus_id=lid,target=target,status=status,
                   direct=toset(r['source'] for r in hits if r['source'] in carriers),
                   intermediate=toset(r['source'] for r in hits if r['source'] not in carriers),
                   contig=anchor['contig'] if anchor else '.',
                   start=median_low(r['start'] for r in hits) if anchor else '.',
                   end=median_low(r['end'] for r in hits) if anchor else '.')


def parse(args, roles, targets, intermediate, folders):
    headers = 'locus_id source target near'.split()+HIT+'L L_reason R R_reason status'.split()
    order = 'locus_id a b same opposite relative'.split()
    if args.replay:
        signs = records(args.replay/'orientation.tsv')
    else:
        signs = list(orient(folders))
    write(args.output/'orientation.tsv',order,signs)
    orientation = {(r['locus_id'],r['a'],r['b']):r['relative'] for r in signs}
    rows = defaultdict(list)
    for target in targets:
        for folder, selected in zip(folders,intermediate):
            reads = [(lid,g) for lid in sorted(roles) for g in sorted(selected[lid])]
            if not reads:
                continue
            for r in projection(folder,target,reads):
                rows[r['locus_id'],target].append(r)
    write(args.output/'sources.tsv',headers,(r for group in rows.values() for r in group))
    return rows,orientation


def family_roles(path):
    for row in records(path):
        if row['status'] not in ('ONE_LABEL','TWO_LABELS'):
            continue
        original = {g for g in CARRIERS if row[g+'_state']=='PRESENT_ANNOTATED'}
        yield row['locus_id'],(set(CARRIERS),original)


def relatives(args):
    roles = dict(family_roles(args.family))
    rows,orientation = parse(args,roles,RELATIVES,[{lid:set(CARRIERS) for lid in roles}],[args.panel])
    calls = list(decide(rows,roles,defaultdict(list),orientation,{},2))
    write(args.output/'audit.tsv',list(calls[0]),calls)
    supported = defaultdict(dict)
    for r in calls:
        if r['status']=='FULL_PAIR':
            supported[r['locus_id']][r['target']]=r
    sites = []
    family = {r['locus_id']:r for r in records(args.family)}
    for lid, groups in sorted(supported.items()):
        for g in CARRIERS:
            sites.append(dict(locus_id=lid,source=g,**{k:family[lid][g+'_'+k] for k in ['contig','start','end']}))
        for g,r in sorted(groups.items()):
            sites.append(dict(locus_id=lid,source=g,**{k:r[k] for k in ['contig','start','end']}))
    write(args.output/'sites.tsv','locus_id source contig start end'.split(),sites)
    print('relative status',Counter(r['status'] for r in calls),'intermediate loci',len(supported))


def outer_groups(readouts, status):
    return {'suzukii' if g=='biarmipes' else g for g,r in readouts.items()
            if g in TARGETS and r['status']==status}


def project_new(args):
    sources = defaultdict(set)
    for r in records(args.sites):
        sources[r['locus_id']].add(r['source'])
    roles = {lid:r for lid,r in family_roles(args.family) if lid in sources}
    rows,orientation = parse(args,roles,NEAR+TARGETS,[sources],[args.panel])
    calls = list(decide(rows,roles,masks(args.merged),orientation,{},2))
    write(args.output/'audit.tsv',list(calls[0]),calls)
    by_locus = defaultdict(dict)
    for r in calls:
        by_locus[r['locus_id']][r['target']] = r
    result = []
    for lid, group in sorted(by_locus.items()):
        bridges = sources[lid]-set(CARRIERS)
        outer = outer_groups(group,'JOIN')
        empty = {g for g in NEAR if group[g]['status']=='JOIN'}
        # An opposing full template, competing cross or orientation conflict
        # on a tested genome prevents a new polarized candidate.
        conflicts = {g for g,r in group.items() if r['status'].startswith('FULL') or 'CONFLICT' in r['status']}
        gates = []
        if len(roles[lid][1])<2:
            gates.append('ONE_LABEL')
        if 'orena' not in bridges or not bridges & {'teissieri','santomea'}:
            gates.append('RELATIVE_COVERAGE')
        if not empty:
            gates.append('NO_INGROUP_JOIN')
        if len(outer)<2:
            gates.append('FEW_OUTGROUPS')
        if conflicts:
            gates.append('CONFLICT')
        result.append(dict(locus_id=lid,intermediates=toset(bridges),ingroup_joins=toset(empty),
                           outer_groups=toset(outer),conflicts=toset(conflicts),failures=toset(gates)))
    write(args.output/'screen.tsv',list(result[0]),result)
    print('new status',Counter(r['status'] for r in calls),'candidates',sum(r['failures']=='.' for r in result))


def empty(args):
    roles,original,sites,historical = {},{},defaultdict(set),{}
    for r in retained(args.dual):
        lid = r['locus_id']
        original[lid] = {g for g in INGROUP if r[g]=='1'}
        labels = {item.split('/')[0] for item in r['original_members'].split(',')}
        roles[lid] = original[lid],labels
        for g,pt in coordinates(r).items():
            if g in TARGETS:
                historical[lid,g]=pt
            elif r[g]=='0':
                sites[lid].add(g)
    rows,orientation = parse(args,roles,TARGETS,[original,sites],[args.original,args.panel])
    calls = list(decide(rows,roles,masks(args.merged),orientation,historical,1))
    write(args.output/'audit.tsv',list(calls[0]),calls)
    print('empty status',Counter(r['status'] for r in calls))


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode',choices=['empty','relatives','project'])
    for a in ['dual','family','sites','original','merged','panel','output','replay']:
        p.add_argument('--'+a,type=Path,required=a in ('panel','output'))
    args = p.parse_args()
    args.output.mkdir(parents=True)
    {'relatives':relatives,'project':project_new,'empty':empty}[args.mode](args)
