"""Check the priority segment and C103 for nonlocal matches and RefSeq gene overlap."""
import argparse
from collections import defaultdict
import csv
import gzip
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from prepare import candidates
from library import fasta, read, HEADER
from expand import emit


def annotations(assembly, regions):
    table = assembly.with_name(assembly.stem+'_genomic.gff.gz')
    if not table.is_file():
        return {}
    overlaps = defaultdict(lambda:defaultdict(set))
    tracks = defaultdict(list)
    for name,(c,a,b) in regions.items():
        tracks[c].append((a,b,name))
    with gzip.open(table,'rt') as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            c,_,kind,x,y,_,_,_,tags = line.rstrip().split('\t')
            if c not in tracks or kind not in ('CDS','exon','gene'):
                continue
            x,y = int(x)-1,int(y)
            for a,b,name in tracks[c]:
                if x<b and y>a:
                    t = dict(p.split('=',1) for p in tags.split(';') if '=' in p)
                    overlaps[name][kind].update(range(max(a,x),min(b,y)))
                    overlaps[name]['ids'].add(t.get('gene','.'))
    return overlaps


def run(args):
    args.output.mkdir(parents=True)
    stats, details, genes = [], [], []
    for m in sorted(args.maps.glob('D*.GC*')):
        sp,accession = m.name.split('.')
        tag = sp[1:]
        g = 'droYak2' if sp=='Dyak' else 'droEre1'
        assembly, = args.genomes.glob(accession+'.*.fa')
        regions = {r['locus_id']:(r['contig'],int(r['start']),int(r['end']))
                   for r in read(m/'audit.tsv') if r['status']=='PASS'}
        if accession.startswith('GCF'):
            hits = annotations(assembly,regions)
            for name in regions:
                item = hits[name]
                genes.append([name,m.name,*[len(item[k]) for k in ('gene','exon','CDS')],
                              ','.join(sorted(item['ids'])) or '.'])
        data = fasta(args.fly/(g+'.fa'))
        pairs = {name:r for name,r in candidates().items() if name.startswith('P') or name=='C103'}
        with TemporaryDirectory(dir=args.output) as tmp:
            path = Path(tmp)
            byname = defaultdict(list)
            with (path/'query.fa').open('wb') as f:
                for name,r in pairs.items():
                    c,x,y = [r[tag+'_'+k] for k in ('contig','start','end')]
                    seq = data[c][int(x):int(y)]
                    f.write(b'>'+name.encode()+b'\n'+seq+b'\n')
            del data
            subprocess.run(['makeblastdb','-in',str(assembly.resolve()),'-dbtype','nucl','-out','db'],
                           cwd=path,check=True,stdout=subprocess.DEVNULL)
            subprocess.run(['blastn','-task','blastn','-word_size','9','-evalue','1e-8','-dust','yes',
                            '-max_target_seqs','1000','-outfmt','6 '+' '.join(HEADER),
                            '-num_threads','2','-query','query.fa','-db','db','-out','hits.tsv'],
                           cwd=path,check=True)
            with (path/'hits.tsv').open() as f:
                for row in csv.reader(f,delimiter='\t'):
                    name,c,n,u,v,x,y,bits,ev,sim,length = row
                    x,y = sorted([int(x),int(y)])
                    if (int(v)-int(u)+1)/int(n)<.6 or float(sim)<70:
                        continue
                    pos = regions.get(name)
                    where = 'UNPLACED'
                    if pos:
                        t,a,b = pos
                        where = 'LOCAL' if (t == c and x-1 < b+50000 and y>a-50000) else 'DISTANT'
                    details.append([m.name,*row,where])
                    byname[name].append(where)
            for name in pairs:
                matches = byname[name]
                stats.append([name,m.name,len(matches),matches.count('DISTANT') if name in regions else '.'])
    emit(args.output/'genes.tsv','id sample gene_bp exon_bp cds_bp genes',genes)
    emit(args.output/'copies.tsv','id sample qualified_hsps distant_hsps',stats)
    emit(args.output/'details.tsv','sample '+' '.join(HEADER)+' category',details)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ['fly','maps','genomes','output']:
        p.add_argument('--'+k,type=Path,required=True)
    run(p.parse_args())
