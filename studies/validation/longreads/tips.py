"""Point-level match and continuity diagnostic on the retained spanning reads."""
from collections import defaultdict,Counter
import csv
from pathlib import Path
from statistics import median
import sys
from read_live import read,write
import tevox_reads as tr


def run(root,out,run):
    folder=out/run
    wanted=Counter((r['id'],r['query'],int(r['start']),int(r['end']),r['strand'])
                   for r in read(folder/'representatives.tsv'))
    by=defaultdict(list)
    for r in read(folder/'summary.tsv'):
        by[r['contig']].append((r['id'],int(r['start']),int(r['end'])))
    data=defaultdict(list)
    profile=Counter()
    for r in read(root/run/'map.tsv.gz'):
        for k,a,b in by[r['contig']]:
            key=k,r['query'],int(r['tstart']),int(r['tend']),r['strand']
            if not wanted.get(key,0):continue
            values=tr.score(r,a,b)
            if values[-1] not in ('LONG','SHORT'):continue
            wanted[key]-=1
            hits=tr.project(r,a,b)
            tips=sorted(set([a,b]))
            def match(i):return i in hits and hits[i][1]
            exact=all(match(t-1) and match(t) and hits[t][0]-hits[t-1][0]==1 for t in tips)
            continuous=all(all(i in hits and hits[i][0]==hits[t-12][0]+i-t+12
                               for i in range(t-12,t+12)) for t in tips)
            strong=(int(r['mapq'])>=50 and min(values[0:2])>=350 and min(values[2:4])>=75
                    and max(values[4:6])<=2 and abs(values[7]-(b-a))<=max(10,.15*(b-a)))
            for boundary,cut in enumerate(tips):
                for j in range(-12,12):
                    profile[k,boundary,j]+=int(match(cut+j))
            data[k].append([int(match(a-1)),int(match(a)),int(exact),int(continuous),
                            int(strong),values[6],values[8],r['strand']])
    if any(wanted.values()):raise ValueError('read set mismatch')
    rows=[]
    columns=[]
    for k,stats in sorted(data.items()):
        n=len(stats)
        sums=[sum(row[i] for row in stats) for i in range(5)]
        med=[median(row[i] for row in stats) for i in [5,6]]
        strands={row[-1] for row in stats if row[4]}
        scores=[]
        for (name,i,j),value in sorted(profile.items()):
            if name==k:
                columns.append([k,run,i,j,n,value])
                scores.append(value)
        rows.append([k,run,n,*sums,len(strands),*med,len(scores),sum(2*x>n for x in scores),min(scores)])
    write(folder/'positions.tsv','id run cut offset n exact'.split(),columns)
    write(folder/'tips.tsv',('id run n first_base second_base pair_exact all24_ungapped '
          'strong strong_strands median_observed median_matched columns majority min_exact').split(),rows)


if __name__=='__main__':
    csv.field_size_limit(8*1024*1024)
    for label in sys.argv[3:]:run(Path(sys.argv[1]),Path(sys.argv[2]),label)
