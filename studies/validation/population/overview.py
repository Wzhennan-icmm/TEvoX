"""One row per nominated locus. Keep assay units and sample identities separate."""
from pathlib import Path
import sys
from collections import Counter
from links import tr,mx
from batch_score import OLD,NEW,FOCUS
from host_score import read,write


def assemble(out):
    counts={(r['id'],r['sample']):r for r in read(out/'batch/counts.tsv')}
    calls={r['id']:r for r in read(out/'batch/loci.tsv')}
    placed={r['id']:r for r in read(out/'host/audit.tsv') if r['assembly']=='droYak2'}
    assoc={r['id']:r for r in read(out/'reads/association.tsv') if r['holm_two']!='.'}
    short={(r['id'],r['state']):r for r in read(out/'illumina/junctions.tsv')}
    direction=Counter()
    total=Counter()
    for r in read(out/'repeat_bases/confirmation.tsv'):
        direction[r['id'],'new']+=int(r['both'])
        total[r['id'],'new']+=1
    for r in read(out/'bases/confirmation.tsv'):
        if r['decision']!='KEEP':continue
        direction[r['id']]+=int(r['both'])
        total[r['id']]+=1
    per=['long','short','equivalent_short','state']
    header=['id','alias','droYak2','location_check',*[s+'_'+c for s in [OLD,NEW] for c in per],
            'pacbio_status','both_refs','tested_reads','both_refs_second','tested_second','host_holm_two']
    states=['left','right','short']
    header+=[st+'_'+c for st in states for c in ['starts','exact24','status']]
    result=[]
    for k in sorted(FOCUS):
        h=placed.get(k,{})
        alias={'F0019':'S032538','F0023':'S033455','F0006':'S013793'}.get(k,'.')
        row=[k,alias,h.get('junction','.'),h.get('result','.')]
        for sample in (OLD,NEW):
            r=counts.get((k,sample),{})
            row.extend(r.get(c,'.') for c in per)
        row.extend([calls[k]['status'],direction[k] if total[k] else '.',total[k] or '.',
                    direction[k,'new'] if total[k,'new'] else '.',total[k,'new'] or '.',
                    assoc.get(k,{}).get('holm_two','.')])
        for state in states:
            row.extend(short.get((k,state),{}).get(f,'.') for f in ['starts','exact24','status'])
        result.append(row)
    write(out/'focus.tsv',header,result)


if __name__=='__main__':assemble(Path(sys.argv[1]))
