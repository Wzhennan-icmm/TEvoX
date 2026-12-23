"""Map projected GCA neighborhoods back to whole genomes of the other carrier."""
from argparse import ArgumentParser
import csv
import gzip
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from copy_host import pairs, coords, counts, table
from tevox_orthology import sequences

SPAN = 30000
SAMPLES = ['GCA_047112585','GCA_047116545']
OPTIONS = '-x asm20 -k19 -w10 -p0.4 -N20 -c --eqx -t1'.split()


def align(panel, genomes, data):
    files = []
    for sample in SAMPLES:
        fa, = genomes.glob(sample+'.*.fa')
        files.append(fa)
    for i, sample in enumerate(SAMPLES):
        with TemporaryDirectory() as tmp:
            query = Path(tmp)/'query.fa'
            assembly = sequences(files[i])
            with query.open('wb') as f:
                for k,rows in panel.items():
                    hit = rows[i]
                    a,b = coords(hit)
                    piece = assembly[hit['contig']][a-SPAN:b+SPAN]
                    if len(piece)!=b-a+2*SPAN:
                        raise ValueError('not enough flanks')
                    f.write(b'>'+k.encode()+b'\n'+piece+b'\n')
            del assembly
            result = subprocess.run(['minimap2',*OPTIONS,str(files[1-i]),str(query)],
                                    stdout=subprocess.PIPE,check=True)
            with gzip.open(data/(sample+'.target.paf.gz'),'xb') as f:
                f.write(result.stdout)


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument('data',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--genomes',type=Path)
    p.add_argument('--source',type=Path, help='initial extraction of competitor annotations')
    args = p.parse_args()
    panel = pairs(args.data)
    if args.genomes:
        align(panel,args.genomes,args.data)
    results,cores = [],[]
    for i,sample in enumerate(SAMPLES):
        with gzip.open(args.data/(sample+'.target.paf.gz'),'rt') as f:
            hits = list(csv.reader(f,delimiter='\t'))
        for k,rows in panel.items():
            q,t = rows[i],rows[1-i]
            a,b = coords(q)
            evidence = []
            for hit in hits:
                if hit[0]!=k or not 30<=int(hit[11])<255 or 'tp:A:P' not in hit:
                    continue
                if int(hit[2])<=SPAN and int(hit[3])>=SPAN+b-a:
                    x,y = coords(t)
                    cores.append(dict(locus_id=k,source=sample,target_contig=t['contig'],
                                      expected_start=x,expected_end=y,hit_contig=hit[5],
                                      hit_start=int(hit[7]),hit_end=int(hit[8]),
                                      strand=hit[4],mapq=hit[11]))
                if hit[5]!=t['contig']:
                    continue
                values = counts(hit,(SPAN,SPAN+b-a),coords(t))
                if values is not None:
                    evidence.append(values)
            values = evidence[0] if len(evidence)==1 else []
            accepted = bool(values and min(values[1:3])>=70 and min(values[0::3])>=280)
            results.append(dict(locus_id=k,source=sample,spans=len(evidence),
                                exact=','.join(map(str,values)) or '.',host=int(accepted)))
    table(args.output,results)
    bed = args.data/'competitors.bed'
    if args.source:
        with (args.source/'te.bed').open() as stream, bed.open('x') as out:
            for line in stream:
                _, c, x, y, _ = line.split('\t')
                if any(r['hit_contig']==c and int(x)<r['hit_end'] and int(y)>r['hit_start'] for r in cores):
                    out.write(line)
    with bed.open() as f:
        rows = list(csv.reader(f,delimiter='\t'))
    for hit in cores:
        entries = [name for _,c,x,y,name in rows if c==hit['hit_contig'] and
                   int(x)<hit['hit_end'] and int(y)>hit['hit_start']]
        hit['annotations'] = ','.join(sorted(set(entries))) or '.'
        hit['expected_overlap'] = int(hit['target_contig']==hit['hit_contig'] and
                                      hit['expected_start']<hit['hit_end'] and hit['expected_end']>hit['hit_start'])
    table(args.output.with_name('core.tsv'),cores)


if __name__=='__main__':
    main()
