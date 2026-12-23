"""Conservative cluster-wide veto after LTR structural recovery."""
from pathlib import Path
import csv
import sys
from denovo_score import table,write

def audit(data,out):
    rows=table(data/'calibration.tsv')
    cluster={r['index']:r['cluster'] for r in rows}
    blocked=set((data/'excluded.txt').read_text().splitlines())
    flags=set()
    top={}
    for mode in ['library','control']:
        with (data/(mode+'.ltr.tsv')).open() as f:
            for r in csv.reader(f,delimiter='\t'):
                i=r[0][1:]
                if float(r[8])>1e-8: continue
                if mode=='control' or r[1] in blocked:
                    flags.add(cluster[i])
                elif r[1]=='Dere.droEre1.TE_00000683_LTR#LTR/Gypsy':
                    val=(float(r[7]),abs(int(r[4])-int(r[3]))+1,r[9])
                    top[i]=max(top.get(i,val),val)
    keep=[r for r in rows if r['cluster'] not in flags]
    write(out/'ltr-review.tsv','cluster index status label_half gap_overlap gypsy_span gypsy_identity',
          ([r['cluster'],r['index'],'EXCLUDED' if r['cluster'] in flags else 'REVIEW',r['half_ltr'],
            r['gap_overlap'],*top.get(r['index'],(0,'.','.'))[1:]] for r in rows))
    print('Clusters vetoed',sorted(flags),'remaining',len(set(cluster.values())-flags),
          'regions',len(keep),'annotated >=50%',sum(int(r['half_ltr']) for r in keep))

if __name__=='__main__':
    audit(*map(Path,sys.argv[1:]))
