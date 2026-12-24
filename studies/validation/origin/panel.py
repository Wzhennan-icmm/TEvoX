"""Bridge alpha.15 localization and external model data to tevox-origin."""
from pathlib import Path
import sys
from protein import read,write
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
from tevox_origin import PANEL,show


def index(path):
    rows=read(path)
    data={r['locus_id']:r for r in rows}
    if len(data)!=len(rows):
        raise ValueError('duplicate at '+str(path))
    return data


def run(base,splice,copies,protein,output):
    loci=index(base/'long.tsv')
    controls=index(base/'markers.tsv')
    verdict=index(splice/'verdict.tsv')
    dispersed=index(copies/'report.tsv')
    if loci.keys()!=verdict.keys() or len(loci)!=270 or len(controls)!=23 or not loci.keys()<=dispersed.keys():
        raise ValueError('incomplete benchmark')
    outer = {r['genome_id'] for r in read(base/'groups.tsv')}
    outside = {k:set() for k in loci}
    for r in read(protein/'positions.tsv'):
        g={'ananassae':'droAna2'}.get(r['species'],r['species'])
        if r['state']=='INTRON' and g in outer:
            outside[r['locus_id']].add(g)
    rows=[]
    for k,r in sorted(loci.items()):
        conflict = 'CONFLICT' in (r['projection_decision'], r['arm_decision'])
        veto = r['mosaic'] in ('EXCLUDED','CROSSES_BOUNDARY') or r['outcome']=='VETO'
        rows.append((k,'LONG',r['projection_J'],r['projection_F'],r['arm_J'],r['arm_F'],
                     int(conflict),int(veto),verdict[k]['decision'],show(outside[k]),dispersed[k]['status']))
    for k,r in sorted(controls.items()):
        veto = r['expanded_mosaic'] in ('EXCLUDED','CROSSES_BOUNDARY')
        rows.append((k,'SHORT','.','.','.','.',int(r['status']=='conflict'),int(veto),
                     'UNASSESSED','.','UNASSESSED'))
    write(output,' '.join(PANEL),sorted(rows))


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))
