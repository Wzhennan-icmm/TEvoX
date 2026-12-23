"""Test the effect of exact whole components embedded in chromosomes."""
from collections import Counter
import gzip
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts'))
import tevox_locate as loc
import tevox_bridge as br
import tevox_multihop as multi


def reduced(source, chart, dest):
    records=list(br.rows(chart, ['contig','chromosome','start','end','length','strand']))
    multiplicity=Counter(r['contig'] for r in records)
    labels={r['contig']:r for r in records if multiplicity[r['contig']]==1}
    if not labels or labels.keys() & {r['chromosome'] for r in labels.values()}:
        raise ValueError('missing or nested aliases')
    complement=bytes.maketrans(b'ACGTRYMKSWBDHVN',b'TGCAYRKMSWVHDBN')
    dna=dict(loc.fasta_records(source))
    for k,r in labels.items():
        a,b=int(r['start']),int(r['end'])
        other=dna[r['chromosome']]
        piece=other[a:b]
        if r['strand']=='-':
            piece=piece.translate(complement)[::-1]
        if (not 0<=a<b<=len(other) or r['strand'] not in ('+','-') or b-a!=int(r['length'])
                or b-a<10000 or dna[k]!=piece):
            raise ValueError('alias differs from chromosome '+k)
    with gzip.open(dest,'xb',compresslevel=1) as out:
        for k,d in dna.items():
            if k not in labels:
                out.write(b'>'+k.encode()+b'\n'+d+b'\n')
    print('Exact secondary records',len(labels),'bases',sum(len(dna[k]) for k in labels))


def adapt(chain,single,dest):
    s=dest/'stage2'
    (s/'forward').mkdir(parents=True)
    (dest/'stage1').mkdir()
    for rel in ('stage1/calls.tsv','stage2/coordinates.tsv'):
        (dest/rel).write_bytes((chain/rel).read_bytes())
    for file, fields in [('calls.tsv',multi.OUTPUT),('audit.tsv',('locus_id','genome_id','status')),
                         ('forward/audit.tsv',('locus_id','genome_id','direct_status','decision'))]:
        rows=[]
        for base in (chain/'stage2',single/'stage1'):
            rows.extend(r for r in br.rows(base/file,fields) if r['genome_id']=='elegans')
        multi.save(s/file,fields,rows)


if __name__=='__main__':
    {'reduced':reduced,'adapt':adapt}[sys.argv[1]](*map(Path,sys.argv[2:]))
