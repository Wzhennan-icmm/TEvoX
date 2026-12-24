"""Join records only by their original locus. Keep annotation and geometry separate."""
from collections import defaultdict,Counter
from pathlib import Path
import sys
from replicate_study import read,write


def reference(scratch,bundle):
    rows = []
    loci = {r['locus_id'] for r in read(bundle/'replicate/genomic/summary.tsv')}
    prev = {r['locus_id']:r for r in read(scratch/'a17/TEvoX-validation/ledger.tsv')}
    for panel in ('trim','genome'):
        for r in read(scratch/f'a18/TEvoX-validation/period/{panel}/summary.tsv'):
            k = r['locus_id']
            if panel=='genome' and k not in loci:
                continue
            prior = prev.get(k,{})
            rows.append([k,panel,r['original'],r['disposition'],prior.get('status','.'),
                         prior.get('groups_J','.'),r['family']])
    if len(rows)!=90:
        raise ValueError('expected 10 G and 80 R records')
    write(bundle/'prior.tsv','locus_id panel upstream period geometry groups family'.split(),rows)


def tag(rows):
    return ','.join(sorted(r['family'] for r in rows if r['priority']=='1')) or '.'


def score(src,out):
    shadow,masked,cds = defaultdict(list),defaultdict(list),defaultdict(set)
    for r in read(out/'replicate/genomic/summary.tsv'):
        shadow[r['locus_id']].append(r)
    for name in ('longG','longR'):
        for r in read(out/f'replicate/{name}/summary.tsv'):
            masked[r['locus_id'][1:]].append(r)
    for r in read(out/'copies/coding/coding.tsv'):
        if int(r['core_cds_bp'])==int(r['core_end'])-int(r['core_start']):
            cds[r['locus_id']].add((r['species'],r['assembly'],r['gene']))
    rows = []
    for r in read(src/'prior.tsv'):
        k = r['locus_id']
        a,b = shadow.pop(k,[]),masked.pop(k)
        if r['panel']=='genome' and not a:
            raise ValueError('missing short-copy screen')
        labels = ','.join(sorted({g for s,t,g in cds[k] if t=='GCA'})) or '.'
        coverage = len({(s,t) for s,t,g in cds[k]})
        count = sum(int(x['blocks']) for x in b)
        max_named = max((int(x['blocks']) for x in b if x['family'] not in ('.','VETO')),default=0)
        if coverage:
            flag = 'CDS_CONFLICT'
        elif any(x['priority']=='1' and x['decision']=='EXCLUDED' for x in a+b):
            flag = 'EXCLUDED_RIVAL'
        elif max_named<3:
            flag = 'NO_MASKED_FAMILY'
        elif tag(b)=='.':
            flag = 'NO_REPLICATED_SIGNAL'
        elif r['upstream'] not in ('HOMOLOGY_REVIEW','UNAUDITED'):
            flag = 'UPSTREAM_STOP'
        else:
            flag = 'CHECK_SELECTION'
        rows.append([*r.values(),sum(int(x['blocks']) for x in a) if a else '.',tag(a),count,
                     max_named,tag(b),coverage,labels,flag])
    if shadow or masked:
        raise ValueError('orphan calls')
    write(out/'loci.tsv',('locus_id panel upstream period geometry groups family short_blocks '
          'short_priority masked_blocks max_named_blocks masked_priority coding_evidence genes flag').split(),rows)
    brackets = defaultdict(dict)
    for r in read(out/'bridge/brackets.tsv'):
        if r['min_hsp']=='400':
            brackets[r['target']][r['route']] = r
    distal = []
    for r in read(out/'continuity/far/summary.tsv'):
        hit = brackets[r['target']]
        joint = hit['combined']
        if joint['contig']!=r['contig'] or joint['strand']!=r['strand']:
            raise ValueError('cross-method reference mismatch')
        distal.append([r['target'],r['contig'],r['strand'],joint['start'],joint['end'],
                       hit['direct']['target_span'],joint['target_span'],joint['dm_span'],joint['status'],
                       r['candidate'],r['core_support'],r['context_error'],r['decision']])
    if len(distal)!=9:
        raise ValueError('expected original external groups')
    write(out/'host.tsv',('target contig strand bracket_start bracket_end direct_span combined_span '
                         'dm6_span bracket_state candidate core_support context_error decision').split(),distal)


if __name__=='__main__':
    {'reference':reference,'score':score}[sys.argv[1]](*map(Path,sys.argv[2:]))
