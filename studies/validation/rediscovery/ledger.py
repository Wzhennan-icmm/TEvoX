"""One row per genome nomination. This table supplies review flags, never tree states."""
from pathlib import Path
from collections import Counter
import sys
from focus import read, write


def index(file):
    records = read(file)
    unique = {r['locus_id']:r for r in records}
    if len(records)!=len(unique):
        raise ValueError('duplicate in '+str(file))
    return unique


def score(data,out):
    family = index(out/'search/evidence.tsv')
    geometry = index(out/'joins/geometry.tsv')
    genes = index(out/'refseq/summary.tsv')
    coords = {(r['locus_id'],r['sample']):r for arm in ('.','rescue','one')
              for r in read(data/'genome'/arm/'coords.tsv')}
    if set(family)!=set(geometry) or set(genes)-{'A096928'}!=set(family):
        raise ValueError('panel mismatch')
    table = []
    counts = Counter()
    for k,r in sorted(family.items()):
        p = geometry[k]
        g = genes[k]
        if not (r['tier']==p['tier']==g['tier']):
            raise ValueError('tier mismatch')
        positions = []
        for taxon in ('yakuba','erecta'):
            a = coords[k,taxon]
            positions.extend(a[n] for n in ('contig','start','end','strand'))
        # Never count a partial or single-sided discovery as a validated insertion.
        if r['veto']!='.':
            code = 'EXCLUDED'
        elif p['returned']!='1':
            code = 'UNVERIFIED'
        elif p['splice_alert']=='1':
            code = 'SPLICE_RISK'
        elif r['crossing_refs']!='0':
            code = 'HOST_MATCH'
        elif 'REGISTERED' not in r['leads']:
            code = 'NO_SECURE_FAMILY'
        elif p['status']!='GEOMETRY_ONLY':
            code = 'CHECK_OUTGROUPS'
        else:
            code = 'CHECK_INSERTION'
        counts[code]+=1
        table.append((k,*positions,a['controls'],*(v for key,v in r.items() if key!='locus_id'),
                      g['yakuba_context'],g['erecta_context'],*(v for key,v in p.items()
                      if key not in ('locus_id','tier','no_overlap')),code))
    header = (['locus_id']+[g+'_'+c for g in ('yakuba','erecta') for c in ('contig','start','end','strand')]
              +['controls']+list(r)[1:]+['yakuba_context','erecta_context']
              +[k for k in p if k not in ('locus_id','tier','no_overlap')]+['screen'])
    write(out/'ledger.tsv',header,table)
    write(out/'decisions.tsv',['screen','loci'],sorted(counts.items()))


if __name__=='__main__':
    score(*map(Path,sys.argv[1:]))
