"""Explore short matches in two priority probes and high-density overlapping main gaps."""
from collections import defaultdict
from pathlib import Path
import csv
import gzip
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
import tevox_denovo as dn
from denovo_overlap import read, subset

def prepare(ov,gaps,old,out):
    out.mkdir()
    subset(gaps,{r['locus_id'] for r in read(ov) if r['panel']=='main'},out/'primary')
    subset(old,{'P09','P10'},out/'historical')
    for name in ['positions.tsv','bodies.fa','pairs.tsv']:
        with (out/name).open('x') as f:
            for part in ['primary','historical']:
                with (out/part/name).open() as src:
                    if name.endswith('.tsv') and part=='historical': next(src)
                    f.writelines(src)

def extract(panel,folder,out):
    pairs={r['locus_id']:(r['left_id'],r['right_id']) for r in read(panel/'pairs.tsv')}
    positions=list(read(panel/'positions.tsv'))
    with out.open('x',newline='') as f:
        writer=csv.writer(f,delimiter='\t',lineterminator='\n')
        writer.writerow('locus_id genome_id local_pairs distant_pairs complex_distant_pairs strongest_distant_min_bits'.split())
        for g in ['droYak2','droEre1']:
            passed=defaultdict(list)
            with gzip.open(folder/(g+'.gz'),'rt') as src:
                for row in csv.reader(src,delimiter='\t'):
                    if float(row[9])<70 or float(row[8])>0.01: continue
                    h=dn.convert(row)
                    if min(h.qe-h.qs,h.re-h.rs)>=35 and (h.qe-h.qs)*5>=2*h.length:
                        passed[h.query].append((h,None))
            for r in positions:
                if r['genome_id']!=g: continue
                k=r['locus_id']
                join=dn.combine(*(passed[q] for q in pairs[k]))
                if join is None:
                    raise ValueError('saturated probe, review explicitly')
                remote=[(min(a.entropy,b.entropy),score) for c,x,y,a,b,score,_ in join
                        if not dn.proximity(c,x,y,r['contig'],int(r['start']),int(r['end']),50000)]
                writer.writerow([k,g,len(join)-len(remote),len(remote),sum(t>=4 for t,s in remote),
                                 max((s for t,s in remote),default='.')])

if __name__=='__main__':
    proc={'prepare':prepare,'extract':extract}[sys.argv[1]]
    proc(*map(Path,sys.argv[2:]))
