#!/usr/bin/env python3
"""Audit splice alternatives, family evidence and polarity of paired long or short alleles.

Use a panel of already localized candidate loci. A join describes geometry.
It is not proof of an ancestral empty site. No result automatically enters a tree.
"""
import argparse
from collections import Counter
import csv
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

from tevox_relic import identifier, write
from tevox_ultrashort import replay

VERSION = '0.5.0-alpha.19'
PANEL = ('locus_id target projection_J projection_F arm_J arm_F conflict '
         'history_veto splice outside_introns copies').split()
REPORT = ('locus_id target concordant_J joined_groups opposing_groups geometry '
          'splice outside_introns intron_groups copies family_check reference '
          'adjusted_p disposition flags').split()
SPLICE = {'RNA_CDS','MODEL_CDS','CHECK','UNASSESSED','SCREENED_CLEAR'}
COPY = {'DISPERSED_REVIEW','EXCLUDED','INCOMPLETE_SOURCE','INSUFFICIENT_COPIES','UNASSESSED'}


def table(path, columns):
    result = {}
    with path.open(newline='') as f:
        reader = csv.DictReader(f,delimiter='\t')
        fields = reader.fieldnames or []
        if not set(columns)<=set(fields) or len(fields)!=len(set(fields)):
            raise ValueError(f'bad header in {path}')
        for row in reader:
            key = row[columns[0]]
            if None in row or any(not v or v.strip()!=v for v in row.values()):
                raise ValueError(f'incomplete row in {path} at line {reader.line_num}')
            if not identifier(key) or ',' in key or key in result:
                raise ValueError(f'invalid or duplicate key {key} in {path}')
            result[key] = row
    if not result:
        raise ValueError(f'empty input {path}')
    return result


def names(s, groups):
    values = [] if s=='.' else s.split(',')
    if len(set(values))!=len(values) or not set(values)<=groups.keys():
        raise ValueError('duplicate or ungrouped genome in '+s)
    return set(values)


def show(values):
    return ','.join(sorted(values)) or '.'


def assess(row, family, groups):
    k = row['locus_id']
    target,splice,copies = row['target'],row['splice'],row['copies']
    if (target not in ('LONG','SHORT') or splice not in SPLICE or copies not in COPY or
            any(row[f] not in ('0','1') for f in ('conflict','history_veto'))):
        raise ValueError('unrecognized evidence code at '+k)
    pj,pf,aj,af,introns = [names(row[f],groups) for f in
                           ('projection_J','projection_F','arm_J','arm_F','outside_introns')]
    # Intersect genome identities before grouping. Never corroborate one
    # assembly with its sibling or count a second algorithm as another group.
    both = pj & aj
    joins = {groups[x] for x in both}
    others = {groups[x] for x in pf|af}
    old = {groups[x] for x in introns}
    clash = row['conflict']=='1' or bool((pj|aj)&(pf|af)) or bool((pj|aj)&introns)
    if target=='SHORT':
        geometry = 'SHORT_CONTROL'
    elif clash or others:
        geometry = 'OPPOSED'
    elif len(joins)>=2:
        geometry = 'MULTI_JOIN'
    else:
        geometry = 'FEW_GROUPS'

    veto = (row['history_veto']=='1' or copies=='EXCLUDED' or
            family['decision'] in ('EXCLUDED','CROSSES_BOUNDARY'))
    match = family['decision']=='HOMOLOGY_REVIEW'
    spliced = splice in ('RNA_CDS','MODEL_CDS')
    flags = []
    if veto:
        flags.append('VETO')
    if clash:
        flags.append('CONFLICT')
    if geometry!='MULTI_JOIN':
        flags.append(geometry)
    if not match:
        flags.append('NO_SECURE_FAMILY')
    if copies!='DISPERSED_REVIEW':
        flags.append('NO_DISPERSED_SUPPORT')
    if old:
        flags.append('EXTERNAL_INTRON')
    if splice!='SCREENED_CLEAR':
        flags.append(splice)

    if target=='SHORT':
        result = 'SHORT_CONTROL'
    elif veto:
        result = 'VETO'
    elif match and (spliced or old or splice=='CHECK'):
        result = 'SPLICE_AND_HOMOLOGY'
    elif spliced:
        result = 'SHARED_INTRON_POSITION' if len(old)>=2 else 'SPLICE_ALTERNATIVE'
    elif splice=='CHECK' or old:
        result = 'CHECK_SPLICE'
    elif geometry!='MULTI_JOIN':
        result = geometry
    elif not match:
        result = 'NO_FAMILY'
    elif copies!='DISPERSED_REVIEW':
        result = 'CHECK_COPIES'
    elif splice=='UNASSESSED':
        result = 'UNASSESSED_SPLICE'
    else:
        result = 'INSERTION_REVIEW'
    return (k,target,show(both),show(joins),show(others),geometry,splice,show(introns),show(old),
            copies,family['decision'],family['reference'],family['p_adjusted'],result,show(flags))


def audit(panel, group_path, feature_dir, out):
    data = table(panel,PANEL)
    mapping = table(group_path,['genome_id','group_id'])
    groups = {k:r['group_id'] for k,r in mapping.items()}
    if any(not identifier(g) or ',' in g for g in groups.values()):
        raise ValueError('invalid outgroup identifier')
    # Always recompute family decisions over the full archived multiplicity.
    with TemporaryDirectory() as tmp:
        scratch = Path(tmp)
        shutil.copyfile(feature_dir/'features.tsv',scratch/'features.tsv')
        replay(scratch)
        families = table(scratch/'summary.tsv',['locus_id','profile','decision','reference','p_adjusted'])
    if families.keys()!=data.keys() or any(r['profile']!='joint' for r in families.values()):
        raise ValueError('joint family panel must exactly match all input loci')
    rows = [assess(data[k],families[k],groups) for k in sorted(data)]
    counts = Counter((r[1],r[-2]) for r in rows)
    out.mkdir(parents=True)
    extra = ['family','family_strand'] if 'family' in next(iter(families.values())) else []
    if extra:
        rows = [r+tuple(families[r[0]][k] for k in extra) for r in rows]
    write(out/'evidence.tsv',REPORT+extra,rows)
    write(out/'summary.tsv',['target','disposition','loci'],[(*k,v) for k,v in sorted(counts.items())])
    return counts['LONG','INSERTION_REVIEW']


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--version',action='version',version='%(prog)s '+VERSION)
    p.add_argument('--panel',type=Path,required=True,help='TSV with columns '+' '.join(PANEL))
    p.add_argument('--groups',type=Path,required=True,help='outgroup genome_id to group_id mapping TSV')
    p.add_argument('--ultrashort',type=Path,required=True,help='complete tevox-ultrashort joint output directory')
    p.add_argument('--output',type=Path,required=True,help='new output directory')
    args = p.parse_args()
    try:
        n = audit(args.panel,args.groups,args.ultrashort,args.output)
    except (OSError,ValueError,KeyError,TypeError,csv.Error) as exc:
        p.error(str(exc))
    print(f'Candidates for insertion review: {n}. No tree states changed.')


if __name__=='__main__':
    main()
