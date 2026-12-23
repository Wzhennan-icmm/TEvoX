"""Freeze filtered, reference-independent submissions to repeat-family discovery."""
from collections import defaultdict,Counter
from pathlib import Path
import csv
import sys

from indels_pairs import read,table
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'references'))
from prepare import candidates


def known(row,old):
    for k,r in old.items():
        if all(r[name+'_contig']==row[col] and int(r[name+'_end'])>int(row[p+'_start'])
               and int(r[name+'_start'])<int(row[p+'_end'])
               for name,col,p in [('yak','yakuba','y'),('ere','erecta','e')]):
            return k
    return '.'


def run(folder,out,raw=None):
    old=candidates()
    fails=defaultdict(set)
    annotated=set()
    for r in read(folder/'sequence.tsv'):
        if r['qc']!='PASS':
            fails[r['locus_id']].add(r['qc'])
        if r['labels']!='.' and r['genome_id'] in ('droYak2','droEre1'):
            annotated.add(r['locus_id'])
    for dust in ('yes','no'):
        with (folder/f'veto.{dust}.tsv').open() as f:
            for r in csv.reader(f,delimiter='\t'):
                if float(r[8])<=1e-8 and float(r[9])>=85 and int(r[4])-int(r[3])+1>=.70*int(r[2]):
                    fails[r[0].split('.')[0]].add('VETO_SEQ')
    calls=defaultdict(list)
    for r in read(folder/'candidates.tsv'):
        calls[r['locus_id']].append(r)
    results=[]
    for k,rows in calls.items():
        r=next(r for r in rows if r['chosen']=='1')
        status=r['status']
        if fails[k]:
            status=','.join(sorted(fails[k]))
        results.append((k,r['status'],status,known(r,old),int(k in annotated),','.join(x['control'] for x in rows)))
    table(out/'screen.tsv','locus_id initial status prior annotated controls',results)
    print('filtered',Counter((x[1],x[2]) for x in results))
    for panel,extra in [('main',False),('all',True)]:
        pairs=[]
        positions=[]
        for k,initial,status,prior,annotated,controls in results:
            if status!='MULTIPLE' and not(extra and status=='SINGLE'):
                continue
            r=next(r for r in calls[k] if r['chosen']=='1')
            pairs.append((k,k+'.yakuba',k+'.erecta'))
            positions.append((k,'droYak2',r['yakuba'],r['y_start'],r['y_end'],'+'))
            positions.append((k,'droEre1',r['erecta'],r['e_start'],r['e_end'],r['sense']))
        dest=out/panel
        dest.mkdir()
        table(dest/'pairs.tsv','locus_id left_id right_id',pairs)
        table(dest/'positions.tsv','locus_id genome_id contig start end strand',positions)
        if raw:
            path=raw/'all' if extra else raw
            path.mkdir(exist_ok=True)
            with (raw/'input.fa').open('rb') as f:
                seqs={head[1:].strip().decode():next(f) for head in f}
            with (path/'bodies.fa').open('xb') as f:
                for k,y,e in pairs:
                    for key in (y,e):
                        f.write(b'>'+key.encode()+b'\n'+seqs[key])
            for name in ('pairs.tsv','positions.tsv'):
                (path/name).write_bytes((dest/name).read_bytes())


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))
