#!/usr/bin/env python3
"""Return nonoverlapping outgroup flank windows to the original genomes."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

VERSION = '0.5.0-alpha.16'
INSET, SIZE = 1400, 4000
IDENTIFIER = re.compile(r'[A-Za-z0-9][A-Za-z0-9_.-]*')


def records(path, external=False):
    with path.open() as f:
        table = csv.DictReader(f, delimiter='\t')
        columns = table.fieldnames or []
        required = {'genome_id','locus_id','contig','start','end','strand'}
        if external:
            required.update(('sources','state'))
        if len(set(columns)) != len(columns) or not required <= set(columns):
            raise ValueError('bad record header in '+str(path))
        for r in table:
            if None in r or any(not r[k] or r[k].strip() != r[k] for k in required):
                raise ValueError('malformed record in '+str(path))
            if r.get('mask','.') != '.':
                continue
            if (not IDENTIFIER.fullmatch(r['genome_id']) or not IDENTIFIER.fullmatch(r['locus_id'])
                    or r['strand'] not in ('+','-') or not 0 <= int(r['start']) <= int(r['end'])):
                raise ValueError('bad coordinates, name or orientation')
            yield r


def prepare(paths, calls):
    points = {}
    for path in paths:
        for row in records(path):
            key = row['locus_id'],row['genome_id']
            if key in points:
                raise ValueError('duplicate template')
            points[key] = row
    outer = {}
    source_ids = {g for _,g in points}
    for r in records(calls, external=True):
        lid,g = r['locus_id'],r['genome_id']
        key = lid,g
        sources = r['sources'].split(',')
        if (key in outer or g in source_ids or len(set(sources)) != len(sources)
                or r['state'] != ('J' if int(r['start'])==int(r['end']) else 'F')
                or len(sources) < 2 or any((lid,t) not in points for t in sources)):
            raise ValueError('duplicate call, self comparison or missing source')
        outer[key] = r
    return points,outer


def extract(path, queries, f):
    seqs = {}
    dna = None
    with (gzip.open(path,'rb') if path.suffix=='.gz' else path.open('rb')) as stream:
        for line in stream:
            if line.startswith(b'>'):
                name = line.split()[0][1:].decode()
                if name in seqs:
                    raise ValueError('duplicate contig in '+str(path))
                dna = seqs[name] = bytearray()
            else:
                if dna is None:
                    if not line.strip():
                        continue
                    raise ValueError('sequence before FASTA header')
                dna.extend(line.strip().upper())
    for query, row in queries:
        seq = seqs[row['contig']]
        x,y = int(row['start'])-INSET,int(row['end'])+INSET
        if int(row['end']) > len(seq):
            raise ValueError('outgroup call outside contig')
        for side, a, b in [('L',x-SIZE,x),('R',y,y+SIZE)]:
            if a >= 0 and b <= len(seq) and seq[a:b].count(b'N') < .1*SIZE:
                f.write(('>'+query+'.'+side+'\n').encode()+seq[a:b]+b'\n')


def generate(args, events, sources, folder):
    paths = {}
    for value in args.fasta:
        g,_,p = value.partition('=')
        if not p or g in paths:
            raise ValueError('expected one FASTA per genome')
        paths[g] = Path(p)
    targets = defaultdict(list)
    for query,row in events.items():
        targets[row['genome_id']].append((query,row))
    with TemporaryDirectory(dir=folder) as tmp:
        query = Path(tmp)/'distal.fa'
        with query.open('wb') as f:
            for g, batch in sorted(targets.items()):
                extract(paths[g],batch,f)

        def compare(t):
            with (folder/(t+'.paf')).open('w') as f, (folder/(t+'.log')).open('w') as log:
                if query.stat().st_size > 0:
                    opts = ['-k13','-w7','-m35','-n3','-s40','-p0.4','-N10']
                    if getattr(args,'sensitive_return',False):
                        opts = ['-k12','-w5','-A2','-B3','-O6,24','-E2,1','-m35',
                                '-n3','-s60','-p0.35','-N15']
                    subprocess.run(['minimap2','-x','asm20',*opts,'-t1','-c','--eqx',paths[t],query],
                                   stdout=f,stderr=log,check=True)
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            list(pool.map(compare, sorted(sources)))


def anchor(hits, side, row, source):
    candidates = sorted([r for r in hits if int(r[10]) >= 200 and int(r[9]) >= .60*int(r[10])],
                        key=lambda r:-int(r[9]))
    if not candidates:
        return 'UNMAPPED','.', '.'
    h = candidates[0]
    if not 30 <= int(h[11]) < 255 or any(int(v[9]) >= .85*int(h[9]) and (
            v[5] != h[5] or v[4] != h[4] or abs(int(v[7])-int(h[7])) > SIZE)
            for v in candidates[1:]):
        return 'AMBIGUOUS','.', '.'
    sense = '+' if row['strand'] == source['strand'] else '-'
    hit = f'{h[5]}:{h[7]}-{h[8]}:{h[4]}'
    if h[5] != source['contig'] or h[4] != sense:
        return 'CONFLICT',hit,'.'
    upstream = (side == 'L') == (sense == '+')
    gap = (int(source['start'])-int(h[8]) if upstream else int(h[7])-int(source['end']))
    expected = INSET+(SIZE-int(h[3]) if side == 'L' else int(h[2]))
    delta = gap-expected
    return ('MATCH' if gap >= 0 and abs(delta) <= 1000 else 'CONFLICT'),hit,delta


def run(args):
    points,outer = prepare(args.templates,args.calls)
    sources = {s for r in outer.values() for s in r['sources'].split(',')}
    events = {f'Q{i:07d}':outer[k] for i,k in enumerate(sorted(outer))}
    args.output.mkdir(parents=True)
    with (args.output/'queries.tsv').open('w') as f:
        print('query','locus_id','genome_id','contig','start','end','strand','sources',sep='\t',file=f)
        for query, row in events.items():
            print(query,*(row[k] for k in ('locus_id','genome_id','contig','start','end','strand','sources')),
                  sep='\t',file=f)
    if args.replay:
        if (args.replay/'queries.tsv').read_bytes() != (args.output/'queries.tsv').read_bytes():
            raise ValueError('replay coordinates or IDs differ')
    else:
        generate(args,events,sources,args.output)
    paf = defaultdict(list)
    for t in sorted(sources):
        with ((args.replay or args.output)/(t+'.paf')).open() as f:
            for row in csv.reader(f,delimiter='\t'):
                if (len(row) < 12 or int(row[1]) != SIZE or row[0][:-2] not in events
                        or row[0][-2:] not in ('.L','.R') or row[4] not in ('+','-')
                        or not 0 <= int(row[2]) < int(row[3]) <= SIZE
                        or not 0 <= int(row[7]) < int(row[8]) <= int(row[6])
                        or not 0 <= int(row[9]) <= int(row[10]) or not 0 <= int(row[11]) <= 255):
                    raise ValueError('inconsistent reciprocal PAF')
                paf[t,row[0]].append(row)
    totals = defaultdict(Counter)
    with (args.output/'anchors.tsv').open('w') as f, (args.output/'loci.tsv').open('w') as fo, \
            (args.output/'calls.tsv').open('w') as keep:
        print('genome_id','locus_id','source','side','result','hit','offset',sep='\t',file=f)
        print('genome_id','locus_id','state','consistent_pairs','conflicts','result',sep='\t',file=fo)
        with args.calls.open() as source:
            columns = source.readline().rstrip().split('\t')
        writer = csv.DictWriter(keep,fieldnames=columns,
                                delimiter='\t',lineterminator='\n')
        writer.writeheader()
        for name,row in events.items():
            g,lid = row['genome_id'],row['locus_id']
            pairs,conflicts = 0,0
            for t in row['sources'].split(','):
                results = []
                for side in 'LR':
                    status, location, offset = anchor(paf[t,name+'.'+side],side,row,points[lid,t])
                    print(g,lid,t,side,status,location,offset,sep='\t',file=f)
                    results.append(status)
                pairs += results == ['MATCH','MATCH']
                conflicts += 'CONFLICT' in results
            status = 'CONFLICT' if conflicts else 'SUPPORTED' if pairs >= 2 else 'UNRESOLVED'
            print(g,lid,row['state'],pairs,conflicts,status,sep='\t',file=fo)
            if status=='SUPPORTED':
                writer.writerow(row)
            totals[g][status] += 1
    with (args.output/'summary.tsv').open('w') as f:
        print('genome_id','calls','supported','unresolved','conflict',sep='\t',file=f)
        for g, counts in sorted(totals.items()):
            print(g,sum(counts.values()),counts['SUPPORTED'],counts['UNRESOLVED'],counts['CONFLICT'],
                  sep='\t',file=f)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--version',action='version',version='%(prog)s '+VERSION)
    p.add_argument('--calls',type=Path,required=True,help='calls.tsv from tevox-locate')
    p.add_argument('--templates',type=Path,action='append',required=True)
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument('--fasta',action='append',metavar='GENOME=PATH',help='per genome, repeatable')
    source.add_argument('--replay',type=Path,help='reuse query index and PAFs from a previous run')
    p.add_argument('--jobs',type=int,default=1)
    p.add_argument('--output',type=Path,required=True)
    args = p.parse_args()
    if args.jobs < 1:
        p.error('need positive jobs')
    try:
        run(args)
    except (ValueError,OSError,KeyError,subprocess.CalledProcessError) as exc:
        p.error(str(exc))


if __name__ == '__main__':
    main()
