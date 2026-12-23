"""Refit the same short indels with two different intermediate panels."""
from argparse import Namespace
from pathlib import Path
import csv
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
import tevox_joint as joint
import tevox_multihop as multi


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))


def key(r):
    return r['locus_id'],r['genome_id']


def fit(base,out,arms=None,panels=('all','strict','far')):
    out.mkdir(parents=True)
    d = base/'inputs'
    if arms is None:
        arms = [('alpha12',read(d/'prior.tsv'),read(d/'alpha12.tsv')),
                ('chain',read(d/'seed.tsv'),read(base/'chain/calls.tsv'))]
    panel = read(d/'short.tsv')
    strict = set((d/'strict.txt').read_text().splitlines()[1:])
    results = []
    for mode,init,placed in arms:
        for name in panels:
            destination = out/(mode+'_'+name)
            destination.mkdir()
            keep = {r['locus_id'] for r in panel}
            if 'strict' in name:
                keep &= strict
            if 'far' in name:
                keep &= {r['locus_id'] for r in placed if r['genome_id'] in ('droAna2','elegans')}
            for label,rows in [('templates',panel),('seeds',init),('calls',placed)]:
                multi.save(destination/(label+'.tsv'),list(rows[0]),
                           (r for r in rows if r['locus_id'] in keep))
            drops = read(d/('strict_drops.tsv' if 'strict' in name else 'drops.tsv'))
            multi.save(destination/'drops.tsv',list(drops[0]),(r for r in drops if r['locus_id'] in keep))
            run = Namespace(matrix=None,positions=None,templates=[destination/'templates.tsv'],
                   calls=destination/'calls.tsv',bridges=destination/'seeds.tsv',
                   drops=destination/'drops.tsv',dependencies=None,outgroups=d/'groups.tsv',
                   min_groups=2,mode='indel',families=None,block_bp=50000,bootstrap=2000,seed=41,
                   min_support=70.,output=destination/'fit')
            result=joint.run(run)
            target='droEre1,droYak2'
            clade=result['clades'][target]
            retained={k for k,v in result['clades'].items() if v['retained']}
            ref={target,'droSec1,droSim1','dm6,droSec1,droSim1'}
            s=result['stats']
            results.append((mode,name,len(keep),s['loci'],s['filtering'].get('conflict',0),
                        s.get('veto_only_observations',0),len(clade['unique_ids']),clade['blocks'],
                        clade['pct']['loci'],clade['pct']['blocks'],int(clade['retained']),
                        len(retained & ref),len(retained-ref),','.join(clade['failed_deletions']) or '.'))
    joint.write(out/'scores.tsv','method panel input used conflicts dependent unique blocks locus_pct block_pct retained matched extra failed_deletions'.split(),results)


def compare(base,out):
    d=base/'inputs'
    inputs = [('alpha12',read(d/'prior.tsv')+read(d/'alpha12.tsv'))]
    inputs += [(m,read(d/'seed.tsv')+read(base/m/'calls.tsv')) for m in ('chain','shallow')]
    old={key(r):r for r in inputs[0][1]}
    data,detail = [],[]
    for mode,rows in inputs:
        curr={key(r):r for r in rows}
        if mode=='alpha12':
            four=set(map(key,read(d/'alpha12_four.tsv')))
        else:
            last=base/mode/('stage2' if mode=='chain' else 'stage1')
            four={key(r) for r in read(last/'return/audit.tsv') if r['four']=='SUPPORTED'}
        for g in ['ficusphila','takahashii','droAna2','elegans']:
            if mode=='shallow' and g not in ['droAna2','elegans']:
                continue
            group={k for k in curr if k[1]==g}
            initial={k for k in old if k[1]==g}
            same=group & initial
            discordant={k for k in same if any(curr[k][col]!=old[k][col] for col in ('state','contig','strand'))
                        or any(abs(int(curr[k][col])-int(old[k][col]))>8 for col in ('start','end'))}
            result=(mode,g,len(group),len(group-initial),len(initial-group),len(discordant),
                    sum(curr[k]['state']=='J' for k in group),
                    sum(curr[k].get('intermediates','.')!='.' for k in group),
                    sum(int(curr[k].get('depth',0))>=3 for k in group),
                    len(group & four) if g in ('droAna2','elegans') else '.')
            data.append(result)
            for k in sorted(group|initial):
                r=curr.get(k,{})
                detail.append((mode,*k,'LOST' if k not in curr else 'GAIN' if k not in old else
                          'CHANGED' if k in discordant else 'SAME',r.get('state','?'),
                          r.get('intermediates','.'),r.get('depth','.')))
    joint.write(out/'mapping.tsv','method target observations gained lost discordant joined assisted depth3 four'.split(),data)
    joint.write(out/'changes.tsv','method locus_id target comparison state intermediates depth'.split(),detail)


if __name__=='__main__':
    base,output = map(Path,sys.argv[1:])
    fit(base,output)
    compare(base,output)
