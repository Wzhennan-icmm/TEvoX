"""Generate matched non-overlapping local windows. Emit no genomic sequence into archive."""
import csv
from hashlib import sha256
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
from tevox_locate import fasta_records


def read(path):
    with path.open() as f:
        yield from csv.DictReader(f, delimiter='\t')


def run(raw,markers,genome,dest):
    dest.mkdir()
    alleles = {(r['locus_id'],r['sample']):(r['group'],r['body']) for r in
               read(raw/'alleles.tsv') if r['locus_id'].startswith('S')}
    blocks = {r['locus_id']:r for r in read(markers)
              if r['genome_id']=='dm6' and r['locus_id'].startswith('S')}
    if len(blocks)!=17 or set(blocks)!={k for k,g in alleles}:
        raise ValueError('need 17 fixed blocks')
    references = [x[1:] for x in (raw/'library.fa').read_text().splitlines() if x.startswith('>')]
    veto=set((raw/'exclude.txt').read_text().split())
    if len(set(references))!=5306 or len(references)!=5306 or len(veto)!=132 or not veto<=set(references):
        raise ValueError('wrong library')
    with (dest/'inputs.tsv').open('w') as f:
        print('file\tsha256',file=f)
        for path in [raw/'library.fa',raw/'exclude.txt']:
            print(path.name,sha256(path.read_bytes()).hexdigest(),sep='\t',file=f)
    data = {k:v.decode() for k,v in fasta_records(genome) if k in {r['contig'] for r in blocks.values()}}
    with (dest/'queries.tsv').open('w') as f:
        print('query locus_id sample group role length contig start end sha256'.replace(' ','\t'),file=f)
        def record(k,g,group,role,body,chrom='.',a='.',b='.'):
            if set(body)-set('ACGT') or not body:
                if role=='background':
                    return
                raise ValueError('ineligible carrier')
            name=k+'_'+g
            print(name,k,g,group,role,len(body),chrom,a,b,sha256(body.encode()).hexdigest(),sep='\t',file=f)
            print(name,int(role!='background'),body,sep='\t')
        for k,r in sorted(blocks.items()):
            a,b=int(r['start']),int(r['end'])
            n,chrom=b-a,r['contig']
            seq=data[chrom]
            if r['strand']!='+' or r['mask']!='.' or seq[a:b]!=alleles[k,'dm6'][1]:
                raise ValueError('dm6 orientation or sequence')
            record(k,'dm6',alleles[k,'dm6'][0],'target',seq[a:b],chrom,a,b)
            for j in range(200):
                for side,x in [('L',a-200-(j+1)*n),('R',b+200+j*n)]:
                    if 0<=x<=len(seq)-n:
                        record(k,side+str(j+1),'.','background',seq[x:x+n],chrom,x,x+n)
            for (lid,g),(group,body) in sorted(alleles.items()):
                if lid==k and g!='dm6':
                    record(k,g,group,'carrier',body)


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))
