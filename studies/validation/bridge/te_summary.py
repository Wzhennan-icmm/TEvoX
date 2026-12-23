"""Audit identity filters and summarize each TE gate without promoting candidates."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from pathlib import Path

from te_family import enough, verdict
from te_map import records, write, CARRIERS


def summarize(data, output):
    items = []
    def report(panel, metric, n):
        items.append(dict(panel=panel,measure=metric,value=n))

    def counts(panel,rows):
        for k,v in sorted(Counter(r['status'] for r in rows).items()):
            report(panel,k,v)

    loci = records(data/'family/loci.tsv')
    excluded, accepted = set(),defaultdict(set)
    for r in records(data/'family/hits.tsv'):
        if r['panel']=='excluded':
            if not enough(r,.7,85):
                raise ValueError('invalid exclusion')
            excluded.add(r['qseqid'].split('.')[0])
        elif r['action']=='allowed':
            if not enough(r,.6,70):
                raise ValueError('invalid library hit')
            accepted[r['qseqid']].add(r['sseqid'])
    classes = {}
    for r in loci:
        lid = r['locus_id']
        refs = set.intersection(*(accepted[lid+'.'+g] for g in CARRIERS))
        old = r['references']
        r.update(shared_refs=len(refs),excluded_match=int(lid in excluded))
        for g in CARRIERS:
            r[g+'_diverse'] = int(r[g+'_diverse'])
        if (','.join(sorted(refs)) or '.')!=old or verdict(r)!=r['status'] or lid in classes:
            raise ValueError('family audit mismatch at '+lid)
        classes[lid] = r['status']
    counts('family',loci)
    rel = records(data/'relatives/audit.tsv')
    active = {k for k,v in classes.items() if v in ('ONE_LABEL','TWO_LABELS')}
    if {r['locus_id'] for r in rel}!=active or len(rel)!=3*len(active):
        raise ValueError('unexpected number of relative calls')
    counts('relatives',rel)
    anchors = records(data/'anchor.tsv')
    for label in ('ONE_LABEL','TWO_LABELS'):
        counts('relatives_'+label,[r for r in rel if classes[r['locus_id']]==label])
        counts('anchor_'+label,[r for r in anchors if classes[r['locus_id']]==label])
    check = {r['locus_id'] for r in anchors if r['status']=='BOTH_SIDES' and r['locus_id'] in active}
    accepted = Counter()
    paths = sorted((data/'assembly').glob('GC*/audit.tsv'))
    if len(paths)!=4:
        raise ValueError('expected four assembly remaps')
    for p in paths:
        rows = records(p)
        if {r['locus_id'] for r in rows}!=check or len(rows)!=len(check):
            raise ValueError('assembly panel mismatch')
        report('remaps',p.parent.name,sum(r['status']=='PASS' for r in rows))
        accepted.update(r['locus_id'] for r in rows if r['status']=='PASS')
    report('remaps','all_four',sum(v==4 for v in accepted.values()))
    joins = records(data/'joined/audit.tsv')
    follow = records(data/'follow/audit.tsv')
    if {(r['locus_id'],r['target']) for r in joins if r['intermediate']!='.'} != {
            (r['locus_id'],r['target']) for r in follow}:
        raise ValueError('follow-up omitted a site')
    counts('joined',joins)
    counts('follow',follow)
    write(output,['panel','measure','value'],items)


if __name__=='__main__':
    p = ArgumentParser(description=__doc__)
    p.add_argument('data',type=Path)
    p.add_argument('output',type=Path)
    summarize(**vars(p.parse_args()))
