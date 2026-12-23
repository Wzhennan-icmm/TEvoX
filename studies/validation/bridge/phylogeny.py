"""Re-polarize alpha.11 indels. Score the focal branch only after each fit."""
import argparse
import csv
from pathlib import Path
import sys
from collections import defaultdict

sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
import tevox_joint as joint

FAR = {'droAna2','elegans'}
POS = ['locus_id','genome_id','contig','start','end']


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream,delimiter='\t'))


def inputs(base, path, subset, folder):
    records = read(base/'matrix.tsv')
    fields = list(records[0])
    data = {r['locus_id']:r for r in records}
    positions = defaultdict(dict)
    for row in read(base/'positions.tsv'):
        g = row['genome_id']
        if g not in FAR:
            positions[row['locus_id']][g] = row
    for row in records:
        for g in FAR:
            row[g]='?'
    dependencies = []
    seen = set()
    for r in read(path):
        k,g = r['locus_id'],r['genome_id']
        if k not in data:
            continue
        if g not in FAR or (k,g) in seen:
            raise ValueError('unexpected or duplicate distant sample')
        seen.add((k,g))
        data[k][g] = {'J':'0','F':'1'}[r['state']]
        positions[k][g] = r
        if r.get('intermediates','.')!='.':
            dependencies.append((k,g,r['intermediates']))
    if subset=='far':
        data={k:r for k,r in data.items() if any(r[g]!='?' for g in FAR)}
    folder.mkdir(parents=True)
    joint.write(folder/'matrix.tsv',fields,([r[f] for f in fields] for r in data.values()))
    joint.write(folder/'positions.tsv',POS,([positions[k][g][f] for f in POS]
         for k in data for g in sorted(positions[k])))
    joint.write(folder/'drops.tsv',['locus_id','drop_id'],
                ((r['locus_id'],r['drop_id']) for r in read(base/'drops.tsv') if r['locus_id'] in data))
    joint.write(folder/'dependencies.tsv',['locus_id','genome_id','intermediates'],sorted(dependencies))
    (folder/'outgroups.tsv').write_bytes((base/'outgroups.tsv').read_bytes())


def fit(folder,minimum):
    return joint.run(argparse.Namespace(matrix=folder/'matrix.tsv',positions=folder/'positions.tsv',
        drops=folder/'drops.tsv',dependencies=folder/'dependencies.tsv',outgroups=folder/'outgroups.tsv',
        min_groups=minimum,mode='indel',families=None,block_bp=50000,bootstrap=2000,seed=41,
        min_support=70.,output=folder/'fit'))


def run(base,returned,output):
    output.mkdir(parents=True)
    summary=[]
    detail=[]
    for method in ('alpha11','direct','new'):
        for level in ('path','four'):
            for panel in ('all','strict','far','three'):
                previous=base/('both_strict' if panel=='strict' else 'both_checks')
                folder=output/f'{method}_{level}_{panel}'
                calls=returned/f'{method}.{level}.tsv'
                inputs(previous,calls,panel,folder)
                result=fit(folder,3 if panel=='three' else 2)
                target='droEre1,droYak2'
                ref={target,'droSec1,droSim1','dm6,droSec1,droSim1'}
                branch=result['clades'][target]
                recovered={k for k,v in result['clades'].items() if v['retained']}
                s=result['stats']
                locus={r['locus_id']:r for r in read(folder/'fit/loci.tsv')}
                for row in read(calls):
                    if row['locus_id'] in locus:
                        info=locus[row['locus_id']]
                        detail.append((method,level,panel,row['locus_id'],row['genome_id'],row['state'],
                            row.get('intermediates','.'),info['status'],info['unique_clade']))
                summary.append((method,level,panel,len(locus),s['loci'],s['filtering'].get('conflict',0),
                        s.get('veto_only_observations',0),len(branch['unique_ids']),branch['blocks'],
                        branch['pct']['loci'],branch['pct']['blocks'],int(branch['retained']),
                        len(recovered & ref),len(recovered-ref),','.join(branch['failed_deletions']) or '.'))
    joint.write(output/'scores.tsv','method level panel input used conflicts dependent unique blocks locus_pct block_pct retained matched extra failed_deletions'.split(),summary)
    joint.write(output/'distant.tsv','method level panel locus_id genome_id state intermediates status unique_clade'.split(),detail)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('base','returned','output'):
        p.add_argument('--'+name,required=True,type=Path)
    run(**vars(p.parse_args()))
