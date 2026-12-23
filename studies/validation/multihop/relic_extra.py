"""Additional test of all alpha.12 NO_SHARED_REFERENCE intervals, regardless of host anchors."""
import argparse
import csv
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'bridge'))
from te_map import CARRIERS, seqs


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ['fly','loci','anchor','output']:
        p.add_argument('--'+k,type=Path,required=True)
    a = p.parse_args()
    with a.loci.open() as f:
        sites = [r for r in csv.DictReader(f,delimiter='\t') if r['status']=='NO_SHARED_REFERENCE']
    with a.anchor.open() as f:
        anchors = {r['locus_id']:r['status'] for r in csv.DictReader(f,delimiter='\t')}
    if len(sites)!=70 or any(r['excluded_match']!='0' for r in sites):
        raise ValueError('expected the 70 unassigned alpha.12 sites')
    d = a.output
    d.mkdir(parents=True)
    with (d/'extra.fa').open('wb') as fa:
        for g in CARRIERS:
            data = seqs(a.fly/(g+'.fa'))
            for r in sites:
                c,x,y = (r[g+'_'+k] for k in ['contig','start','end'])
                body = data[c][int(x):int(y)]
                if len(body)!=int(y)-int(x):
                    raise ValueError('invalid coordinates')
                fa.write(f">{r['locus_id']}.{g}\n".encode()+body+b'\n')
            del data
    with (d/'extra-pairs.tsv').open('w') as f, (d/'extra-info.tsv').open('w') as info:
        print('locus_id','left_id','right_id',sep='\t',file=f)
        print('locus_id','family','pattern','anchor',sep='\t',file=info)
        for r in sites:
            k = r['locus_id']
            print(k,*(k+'.'+g for g in CARRIERS),sep='\t',file=f)
            print(k,r['family'],r['pattern'],anchors[k],sep='\t',file=info)


if __name__=='__main__':
    main()
