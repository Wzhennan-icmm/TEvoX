"""Assess exact intron positions from independent translated CDS windows."""
from collections import defaultdict
from pathlib import Path
from hashlib import sha256
import csv
import gzip
import re
import sys

HERE = Path(__file__).resolve().parent
CARRIERS = ('yakuba', 'erecta')


def read(path):
    with path.open() as inp:
        return list(csv.DictReader(inp, delimiter='\t'))


def write(path, fields, rows):
    with path.open('w', newline='') as out:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        writer.writerow(fields.split())
        writer.writerows(rows)


def records(file):
    with gzip.open(file, 'rt') as f:
        title = None
        for line in f:
            if line.startswith('>'):
                if title:
                    yield title, ''.join(parts)
                title, parts = line.strip(), []
            else:
                parts.append(line.strip())
        if title:
            yield title, ''.join(parts)


def parse(header, length):
    fields = dict(re.findall(r'\[([a-z_]+)=([^\]]+)\]', header))
    loc = fields.get('location', '')
    strand = '-' if loc.startswith('complement(') else '+'
    if strand == '-':
        loc = loc[11:-1]
    if loc.startswith('join('):
        loc = loc[5:-1]
    if not re.fullmatch(r'\d+\.\.\d+(,\d+\.\.\d+)*', loc) or 'exception' in fields:
        return
    pieces = [(int(i)-1, int(j)) for i,j in re.findall(r'(\d+)\.\.(\d+)', loc)]
    if any(a >= b for a,b in pieces) or any(a[1] >= b[0] for a,b in zip(pieces, pieces[1:])):
        return
    if sum(b-a for a,b in pieces) != (length+1)*3:
        return
    if strand == '-':
        pieces.reverse()
    junctions = {}
    n = 0
    for (a,b),(c,d) in zip(pieces, pieces[1:]):
        n += b-a
        junctions[n] = (b,c) if strand == '+' else (d,a)
    chrom = header.split('|')[1].split('_prot_')[0]
    return chrom, strand, pieces, junctions, fields.get('protein_id','.'), fields.get('gene','.')


def position(model, offset):
    chrom, strand, pieces, junctions = model[:4]
    if offset in junctions:
        return (chrom, strand, *junctions[offset])
    for a,b in pieces:
        if offset < b-a:
            p = a+offset if strand == '+' else b-offset
            return (chrom, strand, p, p)
        offset -= b-a
    raise ValueError('outside CDS')


def anchors(files, base):
    loci = {r['locus_id'] for r in read(base/'splice.tsv') if r['decision']=='SPLICE_COMPATIBLE'}
    anchors = {}
    for species, label in zip(CARRIERS, ('yakGCF','ereGCF')):
        wanted = {(r['contig'],r['strand'],int(r['left']),int(r['right'])):r['locus_id']
                  for r in read(base/'features.tsv') if r['genome']==label and
                  r['locus_id'] in loci and r['feature']=='INTRON'}
        for h,seq in records(files[species]):
            model = parse(h,len(seq))
            if not model:
                continue
            for n,(a,b) in model[3].items():
                locus = wanted.get((*model[:2],a,b))
                i,phase = divmod(n,3)
                if not locus or i < 20 or i+20>len(seq):
                    continue
                query = seq[i-20:i+20]
                if set(query)-set('ACDEFGHIKLMNPQRSTVWY'):
                    continue
                key = (locus,species)
                value = (query,phase,model[4])
                if key not in anchors or value[2]<anchors[key][2]:
                    anchors[key] = value
    return sorted(loci),anchors


def scan(file, probes):
    # A 32/40 match contains at least two exact non-overlapping 4-mers.
    seeds = defaultdict(list)
    for key,(s,phase,protein) in probes.items():
        for i in range(0,40,4):
            seeds[s[i:i+4]].append((key,i))
    pat = re.compile('(?=(%s))' % '|'.join(sorted(seeds)))
    for h,seq in records(file):
        seen = set()
        for m in pat.finditer(seq):
            for key,d in seeds[m[1]]:
                j = m.start()-d
                if j<0 or j+40>len(seq) or (key,j) in seen:
                    continue
                seen.add((key,j))
                s,phase,protein = probes[key]
                left = sum(a==b for a,b in zip(s[:20],seq[j:j+20]))
                if left<14:
                    continue
                right = sum(a==b for a,b in zip(s[20:],seq[j+20:j+40]))
                if right<14 or left+right<32:
                    continue
                model = parse(h,len(seq))
                if model is not None:
                    n = (j+20)*3+phase
                    shifts = sorted(p-n for p in model[3] if 0<abs(p-n)<=12)
                    yield (*key, protein, phase, left, right, model[4], model[5],
                           *position(model,n), ','.join(map(str,shifts)) or '.')


def prepare(raw, base, out):
    out.mkdir()
    files = {r['species']:raw/(r['assembly']+'_translated_cds.faa.gz') for r in read(HERE/'models.tsv')}
    checks = {line.split()[1]:line.split()[0] for line in (HERE/'models.sha256').read_text().splitlines()}
    for f in files.values():
        if sha256(f.read_bytes()).hexdigest()!=checks[f.name]:
            raise ValueError(f)
    loci, probes = anchors(files,base)
    write(out/'anchors.tsv', 'locus_id species protein phase hash40',
          ((k,s,p,phase,sha256(q.encode()).hexdigest()) for (k,s),(q,phase,p) in sorted(probes.items())))
    write(out/'panel.tsv','locus_id species',((k,s) for k in loci for s in files))
    write(out/'windows.tsv','species locus_id source probe phase left right protein gene contig strand start end nearby',
          ((s,*r) for s,f in files.items() for r in scan(f,probes)))


def classify(rows):
    pos = {(r['contig'],r['strand'],r['start'],r['end'],r['phase']) for r in rows}
    if not rows:
        return 'NO_MATCH'
    if len(pos)>1:
        return 'AMBIGUOUS'
    if {r['source'] for r in rows} != set(CARRIERS):
        return 'ONE_PROBE'
    if any(r['nearby']!='.' for r in rows):
        return 'NEARBY'
    return 'INTRON' if rows[0]['start']!=rows[0]['end'] else 'CONTINUOUS'


def score(data,out):
    out.mkdir(exist_ok=True)
    hits = defaultdict(list)
    for r in read(data/'windows.tsv'):
        hits[r['locus_id'],r['species']].append(r)
    result = []
    for item in read(data/'panel.tsv'):
        key = (item['locus_id'],item['species'])
        rows = hits[key]
        status = classify(rows)
        if status in ('INTRON','CONTINUOUS','NEARBY'):
            row = rows[0]
            loc = [row[x] for x in ('contig','strand','start','end','phase')]
            size = int(row['end'])-int(row['start'])
            shifts = set(int(i) for r in rows for i in r['nearby'].split(',') if i!='.')
            ctrl = [size, len(shifts)]
        else:
            loc, ctrl = ['.']*5,['.']*2
        scores = [max((int(r['left'])+int(r['right']) for r in rows if r['source']==s),default='.') for s in CARRIERS]
        result.append((*key,status,*loc,*ctrl,*scores,','.join(sorted({r['protein'] for r in rows})) or '.'))
    write(out/'positions.tsv','locus_id species state contig strand start end phase gap shifted_hits yak40 ere40 proteins', result)


if __name__=='__main__':
    {'prepare':prepare,'score':score}[sys.argv[1]](*map(Path,sys.argv[2:]))
