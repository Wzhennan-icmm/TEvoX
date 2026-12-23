"""Check new shared library matches against historical annotations and noncarriers."""
import argparse
from collections import Counter
import csv
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from expand import CARRIERS, emit
from library import HEADER, fasta, read
from library_segments import build
from polarity import PANEL, WIDTH, search
from polarity_score import supports, select, decide


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ['fly','genomes','merged','anchors','pairs','output']:
        p.add_argument('--'+k,type=Path,required=True)
    args=p.parse_args()
    shared={r['yak'] for r in read(args.pairs/'shared.tsv')}
    pairs=[r for r in read(args.pairs/'pairs.tsv') if r['yak'] in shared]
    d=args.output
    d.mkdir(parents=True)
    if not pairs:
        return
    with (d/'panel.fa').open('xb') as out,(d/'selected.fa').open('xb') as body:
        for sp,(key,_) in CARRIERS.items():
            table={r['id']:r for r in read(args.anchors/(sp+'.tsv'))}
            genome=fasta(next(args.genomes.glob(key+'.*.fa')))
            for r in pairs:
                name=r[sp[1:]]
                item=table[name]
                c,a,b=item['contig'],int(item['start']),int(item['end'])
                seq=genome[c]
                if not WIDTH<=a<b<=len(seq)-WIDTH:
                    raise ValueError('off contig')
                body.write(b'>'+name.encode()+b'\n'+seq[a:b]+b'\n')
                for mode,q in [('full',seq[a-WIDTH:b+WIDTH]),('join',seq[a-WIDTH:a]+seq[b:b+WIDTH])]:
                    out.write(f">{r['yak']}.{sp[1:]}.{mode}\n".encode()+q+b'\n')
            del genome
    details=[]
    with TemporaryDirectory(dir=d) as temp:
        wd=Path(temp)
        labels=build(args.fly,args.merged,wd/'bodies.fa')
        subprocess.run(['makeblastdb','-dbtype','nucl','-in','bodies.fa','-out','db'],
                       cwd=wd,check=True,stdout=subprocess.DEVNULL)
        hits=subprocess.run(['blastn','-task','blastn','-word_size','7','-dust','yes','-evalue','1e-6',
                             '-query',str((d/'selected.fa').resolve()),'-db','db','-max_target_seqs',
                             '1000','-outfmt','6 '+' '.join(HEADER)],cwd=wd,capture_output=True,
                            text=True,check=True)
        for row in csv.reader(hits.stdout.splitlines(),delimiter='\t'):
            if (int(row[4])-int(row[3])+1)/int(row[2])>=.6:
                details.append([*row,labels[row[1]]])
    emit(d/'old_hits.tsv',' '.join(HEADER)+' family',details)
    print(Counter((r[0],r[-1]) for r in details))
    panel=[]
    for args.species in PANEL:
        search(args)
        hits=supports(d/(args.species+'.tsv.gz'))
        for r in pairs:
            a,b=[select(hits[r['yak'],k]) for k in ['yak','ere']]
            panel.append((r['yak'],r['ere'],args.species,a[0],b[0],decide(a,b,r['strand']=='+')))
    emit(d/'panel.tsv','yak ere target yak_hit ere_hit decision',panel)


if __name__=='__main__':
    main()
