"""Disjoint, chromosome-spaced remote markers in existing genome-wide PAF blocks."""
from bisect import bisect_right
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
import re
import sys
from continuity_live import NEAR,fasta,write,run,tables

CHROM = 'chr2L chr2R chr3L chr3R'.split()
EXT = 'divergent divergent_break spaced spaced_break'.split()
FAR = 'droAna2'
HEADER = 'panel locus_id species contig strand cut paired_matches offset'.split()


def alignments(path):
    with path.open() as f:
        for line in f:
            col = line.split()
            chrom,_,q,v,strand,contig,_,a,b = col[:9]
            q,v,a,b = map(int,(q,v,a,b))
            if (chrom not in CHROM or 'tp:A:P' not in col[12:] or not 40<=int(col[11])<=254 or
                    min(v-q,b-a)<600):
                continue
            cigar = next(x[5:] for x in col[12:] if x.startswith('cg:Z:'))
            if not re.fullmatch(r'(?:[0-9]+[=XID])+',cigar):
                raise ValueError('expected eqx CIGAR')
            ops = ''.join(code*int(n) for n,code in re.findall(r'(\d+)(.)',cigar))
            if strand=='-':
                ops = ops[::-1]
            yield chrom,q,v,contig,strand,a,b,ops


def project(fly,g,sites=None):
    points = defaultdict(list)
    for chrom,q,v,contig,strand,a,b,ops in alignments(fly/('dm6_'+g+'.paf')):
        pos = q+300 if sites is None else None
        positions = (range(pos+(-pos)%19,v-299,19) if sites is None else
                     sites[chrom][bisect_right(sites[chrom],q+299):bisect_right(sites[chrom],v-300)])
        if not positions:
            continue
        # Advance by query positions, accounting for target deletions independently.
        prev,idx,t = q,0,0
        for x in positions:
            end = idx+x-prev
            omitted = ops.count('D',idx,end)
            while omitted:
                end+=omitted
                omitted = ops.count('D',end-omitted,end)
            t+=end-idx-ops.count('I',idx,end)
            idx,prev=end,x
            if chrom=='chr3L' and abs(x-NEAR['dm6'])<=500000:
                continue
            if min(t,b-a-t)<300 or set(ops[end-8:end+8])-set('=X'):
                continue
            segment = ops[end-36:end+36]
            marks = segment.count('=') if set(segment)<=set('=X') else '.'
            points[chrom,x].append((contig,strand,a+t if strand=='+' else b-t,marks))
    return {k:z[0] for k,z in points.items() if len(z)==1}


def create(fly,dest):
    dest.mkdir()
    maps = {FAR:project(fly,FAR)}
    grid = {c:sorted(i for g,i in maps[FAR] if g==c) for c in CHROM}
    for g in ('droSim1','droSec1'):
        maps[g] = project(fly,g,grid)
    valid = set.intersection(*(set(z) for z in maps.values()))
    data = {g:dict(fasta(fly/(g+'.fa'))) for g in [*NEAR,FAR]}
    records = []
    for c in CHROM:
        order = sorted((i for chrom,i in valid if c==chrom),
                       key=lambda i:sha256(f'host19:{c}:{i}'.encode()).digest())
        used = []
        for cohort in EXT[::2]:
            for x in order:
                count = maps[FAR][c,x][-1]
                if cohort=='divergent' and (count=='.' or not 40<=count<=51):
                    continue
                if any(abs(z-x)<100000 for z in used):
                    continue
                locations = {'dm6':(c,'+',x,72),**{g:p[c,x] for g,p in maps.items()}}
                seqs = {}
                for g,(contig,strand,cut,n) in locations.items():
                    s = data[g][contig][cut-300:cut+300]
                    seqs[g] = s if strand=='+' else s.translate(str.maketrans('ACGT','TGCA'))[::-1]
                if any(len(s)!=600 or set(s)-set('ACGT') for s in seqs.values()):
                    continue
                used.append(x)
                k = f'{c}_{x}'
                offset = 216+x%49
                records.extend([[cohort,k,g,*loc,offset] for g,loc in locations.items()])
                if sum(row[0]==cohort and row[2]=='dm6' and row[3]==c for row in records)==12:
                    break
    write(dest/'external.tsv',HEADER,records)
    for cohort in EXT[::2]:
        donors,targets,broken = [],[],[]
        for p,k,g,c,z,j,n,offset in records:
            if p!=cohort:
                continue
            s = data[g][c][j-300:j+300]
            if z=='-':
                s = s.translate(str.maketrans('ACGT','TGCA'))[::-1]
            if n!='.':
                chrom,position = k.split('_')
                pos = int(position)
                marker = data['dm6'][chrom][pos-36:pos+36]
                if sum(x==y for x,y in zip(marker,s[264:336]))!=n:
                    raise ValueError('failed CIGAR check '+k)
            if g!=FAR:
                donors.append((k,g,s[:300],s[300:]))
                continue
            query = s[300-offset:780-offset]
            insert = s[-48:] if offset>=240 else s[:48]
            targets.append((k,g,'window',0,'+',query))
            broken.append((k,g,'window',0,'+',query[:offset]+insert+query[offset:]))
        for name,windows in [(cohort,targets),(cohort+'_break',broken)]:
            run('continuity',dest,name,donors,windows,999)
            run('host',dest,'baseline_'+name,donors,windows,999)


if __name__=='__main__':
    create(*map(Path,sys.argv[1:]))
