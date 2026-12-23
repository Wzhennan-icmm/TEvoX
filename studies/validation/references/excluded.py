"""Test residual similarity to directly labelled copies after whole-locus exclusions."""
import argparse
from collections import Counter, defaultdict
import csv
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'independent'))
import families
from library import read, fasta, HEADER
from expand import emit


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ['fly','merged','dual','output']:
        p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args()
    a.output.mkdir(parents=True)
    regions=defaultdict(list)
    cohorts={}
    for arm in ('combined','strict','plus'):
        retained={r['locus_id'] for r in read(a.dual/arm/'filtered.tsv')}
        cohorts[arm]=retained
        for r in read(a.dual/arm/'evidence.tsv'):
            if r['locus_id'] not in retained:
                continue
            for item in r['positions'].split(','):
                g,pos=item.split('/',1)
                if r[g]!='1':
                    continue
                c,span=pos.rsplit(':',1)
                x,y=map(int,span.split('-'))
                regions[g].append((c,x,y,arm,r['locus_id']))
    details=[]
    with TemporaryDirectory(dir=a.output) as td:
        d=Path(td)
        db={}
        with (d/'query.fa').open('wb') as q,(d/'reference.fa').open('wb') as ref:
            for g in sorted(regions):
                seqs=fasta(a.fly/(g+'.fa'))
                for c,x,y,arm,lid in regions[g]:
                    if not 0<=x<y<=len(seqs[c]):
                        raise ValueError('invalid query')
                    q.write(f'>{arm}.{lid}.{g}\n'.encode()+seqs[c][x:y]+b'\n')
                with (a.merged/(g+'.bed')).open() as f:
                    for c,x,y,mid,_,_,fam,_ in csv.reader(f,delimiter='\t'):
                        key=families.exclusion_key(fam)
                        if key in ('DNAREP1_DM','TART_DV'):
                            if mid in db:
                                raise ValueError('duplicate member')
                            ref.write(b'>'+mid.encode()+b'\n'+seqs[c][int(x):int(y)]+b'\n')
                            db[mid]=key
                del seqs
        print(Counter(db.values()),flush=True)
        subprocess.run(['makeblastdb','-in','reference.fa','-dbtype','nucl','-out','db'],
                       cwd=d,check=True,stdout=subprocess.DEVNULL)
        for dust in ['yes','no']:
            subprocess.run(['blastn','-task','blastn','-query','query.fa','-db','db','-dust',dust,
                            '-word_size','11','-perc_identity','85','-qcov_hsp_perc','70',
                            '-max_target_seqs','20','-evalue','1e-8','-num_threads','2',
                            '-outfmt','6 '+' '.join(HEADER),'-out','hits.tsv'],cwd=d,check=True)
            with (d/'hits.tsv').open() as f:
                for r in csv.reader(f,delimiter='\t'):
                    if (int(r[4])-int(r[3])+1)/int(r[2])>=.7:
                        details.append([dust,*r,db[r[1]]])
    emit(a.output/'matches.tsv','dust '+' '.join(HEADER)+' family',details)
    report=[]
    for arm,retained in cohorts.items():
        excluded={r[1].split('.')[1] for r in details if r[1].startswith(arm+'.')}
        rows=list(read(a.dual/arm/'evidence.tsv'))
        table=a.output/(arm+'.tsv')
        emit(table,' '.join(rows[0]),(r.values() for r in rows if r['locus_id'] in retained-excluded))
        dest=a.output/(arm+'.json')
        subprocess.run([sys.executable,'-B',str(Path(families.__file__)), '--evidence',str(table),
                        '--exclude-family','TART_DV','--output',str(dest)],check=True)
        report.append((arm,len(retained),sum(arm==r[3] for v in regions.values() for r in v),
                       len(excluded),len(retained-excluded),','.join(sorted(excluded)) or '.'))
    emit(a.output/'summary.tsv','arm input_loci positive_queries flagged remaining excluded_ids',report)


if __name__=='__main__':
    main()
