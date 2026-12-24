"""Exploratory repeat-unit sensitivity analysis, outside the primary screen."""
import gzip
from collections import defaultdict
import subprocess
from pathlib import Path
import sys
from focus import write
from tevox_ultrashort import profiles, fasta, membership, mo

EXAMPLES = ['G002427','G003165','G006058']


def live(exe, genome, library, members, output):
    exclude = set((library/'exclude.txt').read_text().splitlines())
    membership(members/'members.tsv',exclude)
    loci = mo.alleles(genome/'alleles.tsv')
    with subprocess.Popen([exe],text=True,stdin=subprocess.PIPE,stdout=subprocess.PIPE) as p:
        for name,seq in fasta(library/'library.fa'):
            if name not in exclude:
                print('R',name,seq,file=p.stdin)
        for k in EXAMPLES:
            _,weights = profiles(loci[k],False)
            print('Q',k,len(weights),*(x for w in weights for x in w),file=p.stdin)
        p.stdin.close()
        with gzip.open(output/'cycle.tsv.gz','wt') as f:
            for line in p.stdout:
                f.write(line)
        if p.wait():
            raise RuntimeError('error running cycle diagnostic')


def score(data,out):
    counts = defaultdict(list)
    with gzip.open(data/'cycle.tsv.gz','rt') as f:
        for line in f:
            k,ref,obs,trial = line.split()
            counts[k,ref,int(obs)].append(int(trial))
    assert sorted(k for k,_,_ in counts)==EXAMPLES
    rows = []
    for (k,ref,obs),values in sorted(counts.items()):
        if not values or values[0]!=obs:
            raise ValueError('missing original order')
        ge = sum(s>=obs for s in values)
        rows.append((k,ref,obs,len(values),ge,round(ge/len(values),6)))
    write(out/'blocks.tsv','locus_id ref score orders ge fraction'.split(),rows)


if __name__=='__main__':
    {'live':live,'score':score}[sys.argv[1]](*map(Path,sys.argv[2:]))
