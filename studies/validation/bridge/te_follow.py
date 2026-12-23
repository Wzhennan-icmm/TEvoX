"""Retest original carriers at every empirical-empty bridge hit by BLASTN."""
import argparse
from collections import Counter,defaultdict
from pathlib import Path
from te_map import records, seqs, retained, coordinates, INGROUP, write
from te_assess import masks, decide
from te_score import project, resolve, supports, HIT
from polarity import search


def restore(row):
    for col in ('start','end'):
        if row[col]!='.':
            row[col] = int(row[col])
    return row


def run(args):
    history = records(args.empty/'audit.tsv')
    selected = {(r['locus_id'],r['target']):r for r in history if r['intermediate']!='.'}
    if len(selected)!=14:
        raise ValueError('expected 14 old-panel candidate and target pairs')
    out = args.output
    out.mkdir(parents=True)
    orientation = {(r['locus_id'],r['a'],r['b']):r['relative'] for r in records(args.empty/'orientation.tsv')}
    by_target = defaultdict(set)
    for lid,g in selected:
        by_target[g].add(lid)
    source,roles,prior = defaultdict(list),{},{}
    for row in retained(args.dual):
        lid = row['locus_id']
        observed = {g for g in INGROUP if row[g]=='1'}
        annotations = {m.split('/')[0] for m in row['original_members'].split(',')}
        roles[lid] = observed,annotations
        for g,point in coordinates(row).items():
            if g not in INGROUP:
                prior[lid,g]=point
    for r in records(args.empty/'sources.tsv'):
        k = r['locus_id'],r['target']
        if k in selected and r['source'] not in roles[k[0]][0]:
            source[k].append(restore(r))
    if args.replay:
        audit = [restore(r) for r in records(args.replay/'sources.tsv')]
    else:
        audit = recheck(args,by_target,roles)
    expected = {(lid,target,g) for lid,target in selected for g in roles[lid][0]}
    if len(audit)!=len(expected) or {(r['locus_id'],r['target'],r['source']) for r in audit}!=expected:
        raise ValueError('carrier audit differs from planned follow-up')
    for r in audit:
        source[r['locus_id'],r['target']].append(r)
    cols = 'locus_id source target near'.split()+HIT+'bits L L_reason R R_reason status'.split()
    write(out/'sources.tsv',cols,audit)
    calls = list(decide(source,roles,masks(args.merged),orientation,prior,1))
    for r in calls:
        previous = selected[r['locus_id'],r['target']]['status']
        r['previous'] = previous
        # A previous conflict excludes this pair even if BLASTN fails to
        # reproduce it. Other previous near hits agreed with this same
        # unmodified empirical empty allele, or were missing.
        if r['status']=='JOIN' and previous not in ('JOIN','NO_CARRIER','NO_ANNOTATED_CARRIER'):
            r.update(status='PREVIOUS_CONFLICT',contig='.',start='.',end='.')
    write(out/'audit.tsv',list(calls[0]),calls)
    print(Counter(r['status'] for r in calls))


def recheck(args,by_target,roles):
    out = args.output
    alleles = seqs(args.original/'templates.fa')
    audit = []
    for target, group in sorted(by_target.items()):
        print(target,len(group),flush=True)
        with (out/'panel.fa').open('wb') as f:
            for key, seq in alleles.items():
                if key.split('.')[0] in group and key.split('.')[-1] in ('full','join'):
                    f.write(b'>'+key.encode()+b'\n'+seq+b'\n')
        search(argparse.Namespace(fly=args.fly,genomes=args.outer,species=target,output=out))
        blast = supports(out/(target+'.tsv.gz'))
        far,_ = project(args.original,target,blast)
        for lid in sorted(group):
            for g in sorted(roles[lid][0]):
                hit = resolve([],far,lid,g,blast)
                hit['target'] = target
                audit.append(hit)
    return audit


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for a in ['empty','dual','original','merged','fly','outer','output','replay']:
        p.add_argument('--'+a,type=Path,required=a in ('empty','dual','merged','output'))
    args = p.parse_args()
    if not args.replay and not (args.fly and args.original and args.outer):
        p.error('need --original --fly --outer for BLASTN or --replay for archived hits')
    run(args)
