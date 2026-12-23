"""Archive reduced metrics, synthetic consensuses, positions and digests."""
from pathlib import Path
import hashlib
from shutil import copyfile
import sys

d,indel=map(Path,sys.argv[1:])
bundle=d/'bundle'
pos=bundle/'positions'
pos.mkdir()
copyfile(d/'simulation'/'ancestral.tsv',bundle/'ancestral.tsv')
with (d/'simulation-out'/'consensus.fa').open() as seq, (bundle/'consensus.tsv').open('x') as ts:
    for row in seq:
        print(row[1:].strip(),next(seq).strip(),sep='\t',file=ts)
for name in ['islands.tsv','droYak2.tsv','droEre1.tsv']:
    copyfile(d/name,bundle/name)
for name in ['extra','network']:
    copyfile(d/name/'shared.tsv',bundle/(name+'-shared.tsv'))
groups=['old','gaps','long','single','islands','extra','network','simulation']
with (bundle/'inputs.tsv').open('x') as out:
    print('panel','input','sha256',sep='\t',file=out)
    for panel in groups:
        p=indel if panel=='gaps' else d/panel
        copyfile(p/'positions.tsv',pos/(panel+'.tsv'))
        for file in [p/'bodies.fa',p/'pairs.tsv',p/'positions.tsv',*sorted((d/(panel+'-raw')).glob('*.gz'))]:
            print(panel,file.name,hashlib.sha256(file.read_bytes()).hexdigest(),sep='\t',file=out)
        summary=d/(panel+'-out')
        dst=bundle/panel
        dst.mkdir(exist_ok=True)
        for f in summary.glob('*.tsv'):
            copyfile(f,dst/f.name)
copyfile(indel/'all'/'positions.tsv',pos/'all.tsv')
