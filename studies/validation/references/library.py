"""Screen historical and projected fruit fly intervals against nine published TE libraries."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path
import random
import re
import subprocess

from prepare import candidates

ROOT = Path(__file__).parent
HEADER = 'qseqid sseqid qlen qstart qend sstart send bitscore evalue pident length'.split()
EXCLUDED = re.compile(r'DNA[._ -]*REP[._ -]*1(?![0-9])|(?:^|[^A-Z0-9])D?INE[._ -]*1(?![0-9])|TART', re.I)
OLD = {'Dyak': 'droYak2', 'Dere': 'droEre1'}


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def read(path):
    with path.open() as f:
        yield from csv.DictReader(f, delimiter='\t')


def emit(path, header, rows):
    with path.open('x') as f:
        write = csv.writer(f, delimiter='\t', lineterminator='\n').writerow
        write(header)
        for row in rows:
            write(row)


def fasta(path):
    seqs = {}
    op = gzip.open if path.suffix == '.gz' else open
    with op(path, 'rb') as f:
        for line in f:
            if line.startswith(b'>'):
                chrom = line[1:].split()[0].decode()
                if chrom in seqs:
                    raise ValueError('duplicate FASTA identifier '+chrom)
                seq = seqs[chrom] = bytearray()
            else:
                seq.extend(line.strip().upper())
    return seqs


def checked(folder, download):
    for row in read(ROOT/'library_files.tsv'):
        p = folder/row['path']
        if not p.is_file() and download:
            p.parent.mkdir(exist_ok=True, parents=True)
            subprocess.run(['curl', '-fsSL', '--retry', '2', row['url'], '-o', str(p)], check=True)
        if digest(p) != row['sha256']:
            raise ValueError('source hash mismatch '+str(p))
        yield p


def library(paths, folder, queries):
    meta, summary = {}, []
    with (folder/'library.fa').open('xb') as out:
        for path in paths:
            if not path.name.endswith('.fa.gz'):
                continue
            key = path.name[:-6]
            with gzip.open(path.parents[1]/'info'/(key+'.txt.gz'),'rt') as f:
                table = {r['Name']:r for r in csv.DictReader(f, delimiter='\t')}
            seqs = fasta(path)
            first, n = None, 0
            if {rid.split('#')[0] for rid in seqs} != set(table) or len(seqs) != len(table):
                raise ValueError('mismatched library IDs')
            for rid, seq in seqs.items():
                name, label = rid.split('#')
                r = table[name]
                if label != r['Family'] or len(seq) != int(r['Length']):
                    raise ValueError('mismatched library metadata')
                ident = key+'.'+rid
                meta[ident] = r
                n += len(seq)
                out.write(b'>'+ident.encode()+b'\n'+seq+b'\n')
                if first is None and len(seq) >= 300 and not re.search(b'[^ACGT]', seq):
                    first = rid
                    queries['SELF.'+key] = seq[:250]
            if not first:
                raise ValueError('missing self control')
            summary.append([key,len(seqs),n,first])
    emit(folder/'counts.tsv', ['assembly','consensus_records','bases','self_control'], summary)
    return meta


def historical(args, queries):
    rng = random.Random(812996)
    controls = []
    for sp, g in OLD.items():
        dna = fasta(args.fly/(g+'.fa'))
        k = sp[1:]
        for lid, r in candidates().items():
            c, a, b = r[k+'_contig'], int(r[k+'_start']), int(r[k+'_end'])
            seq = dna[c][a:b]
            if len(seq) != b-a or re.search(b'[^ACGT]',seq):
                raise ValueError('bad historical sequence')
            queries[lid+'.'+sp+'.'+g] = seq
            if lid.startswith('P'):
                shuffled = seq[:]
                rng.shuffle(shuffled)
                queries['SHUFFLE.'+lid+'.'+sp] = shuffled
        pools = defaultdict(list)
        with (args.merged/(g+'.bed')).open() as f:
            for c, a, b, name, _, _, family, _ in csv.reader(f, delimiter='\t'):
                a, b = int(a), int(b)
                if not 80 <= b-a <= 262 or re.search(b'[^ACGT]',dna[c][a:b]):
                    continue
                if family in ('TART_DV','DNAREP1_DM'):
                    group = family
                elif not EXCLUDED.search(family) and family.upper() not in ('?','.','UNKNOWN'):
                    group = 'OTHER'
                else:
                    continue
                pools[group].append((c,a,b,name,family))
        for group in sorted(pools):
            for c,a,b,name,family in rng.sample(pools[group],50):
                key = group+'.'+sp+'.'+name
                queries[key] = dna[c][a:b]
                controls.append([key, c, a, b, family])
        del dna
    emit(args.output/'controls.tsv',['query','contig','start','end','family'],controls)


def blast(folder, meta, queries, dust):
    suffix = '' if dust=='yes' else '_unmasked'
    output = folder/('hits'+suffix+'.tsv')
    fmt = '6 '+' '.join(HEADER)
    cmd = ['blastn', '-task','blastn', '-word_size','7', '-dust',dust,
           '-evalue','0.001', '-max_target_seqs',str(len(meta)), '-num_threads','2',
           '-db','db', '-query','queries.fa', '-outfmt',fmt]
    proc = subprocess.run(cmd,cwd=folder,text=True,capture_output=True,check=True)
    hits, strong, allowed, rows = defaultdict(set), defaultdict(set), defaultdict(set), []
    groups = defaultdict(Counter)
    for hsp in csv.DictReader(proc.stdout.splitlines(), delimiter='\t', fieldnames=HEADER):
        query, hit = hsp['qseqid'], hsp['sseqid']
        r = meta[hit]
        aliases = [r[k] for k in ('Sub-95','Sub-90','Sub-80')]
        blocked = any(EXCLUDED.search(k) for k in [hit, *aliases])
        span = abs(int(hsp['qend'])-int(hsp['qstart']))+1
        coverage = span/int(hsp['qlen'])
        hits[query].add(hit)
        passed = coverage >= .60 and float(hsp['evalue']) <= 1e-8 and float(hsp['pident']) >= 70
        if passed:
            strong[query].add(hit)
            if not blocked:
                allowed[query].add(hit)
        rows.append([*hsp.values(), *aliases, round(coverage,5),int(blocked),int(passed)])
    emit(output, [*HEADER, 'Sub-95','Sub-90','Sub-80','qcov','excluded_alias','strong'],rows)
    flagged = set().union(*(strong[k] for k in queries if k.startswith(('DNAREP1_DM.', 'TART_DV.'))))
    counts = []
    for q, seq in queries.items():
        group, sample, _ = q.split('.',2)
        if group[0] in 'PC' and group[1:].isdigit():
            group = group[0]+('.old' if q.endswith(tuple(OLD.values())) else '.projected')
        if group == 'SHUFFLE':
            sample = q.split('.')[2]
        g = groups[group+'.'+sample]
        g.update(dict(total=1, relaxed=int(bool(hits[q])), strong=int(bool(strong[q])),
                      strong_unflagged=int(bool(allowed[q]))))
        counts.append([q,len(seq),len(hits[q]),len(strong[q]),len(allowed[q])])
    emit(folder/('queries'+suffix+'.tsv'),
         ['query','length','relaxed_subjects','strong_subjects','unflagged_strong_subjects'],counts)
    details = []
    for lid in candidates():
        ks = [k for k in queries if k.startswith(lid+'.')]
        y, e = [[k for k in ks if k.split('.')[1]==sp] for sp in OLD]
        def overlap(a,b,counts):
            return set.union(set(), *(counts[k] for k in a)) & set.union(set(), *(counts[k] for k in b))
        def subfamily(keys):
            return {meta[hit]['Sub-80'] for q in keys for hit in allowed[q]} - {'-','.'}
        old = [f'{lid}.{sp}.{g}' for sp,g in OLD.items()]
        details.append([lid,*(len(hits[q]) for q in old),*(len(strong[q]) for q in old),
                        len(ks)-2, sum(bool(hits[k]) for k in ks if k not in old),
                        sum(bool(strong[k]) for k in ks if k not in old),
                        len(overlap(y,e,hits)),len(overlap(y,e,allowed)),len(overlap(y,e,allowed)&flagged),
                        ','.join(sorted(subfamily(y)&subfamily(e))) or '.'])
    emit(folder/('loci'+suffix+'.tsv'), ['locus_id','yak_relaxed','ere_relaxed','yak_strong',
         'ere_strong','mapped','mapped_with_hits','mapped_strong','shared_relaxed_refs',
         'shared_unflagged_strong_refs','also_in_excluded_controls','shared_unflagged_Sub80'],details)
    return dict(command=cmd, summary=groups)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ['sources','fly','merged','output']:
        parser.add_argument('--'+k,type=Path,required=True)
    parser.add_argument('--download',action='store_true')
    parser.add_argument('--projected',type=Path)
    args = parser.parse_args()
    folder = args.output.resolve()
    folder.mkdir(parents=True)
    files = list(checked(args.sources,args.download))
    queries = {}
    meta = library(files,folder,queries)
    historical(args, queries)
    if args.projected:
        known = candidates()
        for k,seq in fasta(args.projected).items():
            locus, sample, acc = k.split('.',2)
            if locus not in known or sample not in OLD or not acc.startswith('GC') or k in queries:
                raise ValueError('invalid query '+k)
            queries[k] = seq
    with (folder/'queries.fa').open('xb') as f:
        for name,seq in queries.items():
            f.write(b'>'+name.encode()+b'\n'+seq+b'\n')
    subprocess.run(['makeblastdb','-in','library.fa','-dbtype','nucl','-out','db'],
                   cwd=folder, check=True, stdout=subprocess.DEVNULL)
    data = {k:blast(folder,meta,queries,k) for k in ['yes','no']}
    data.update(records=len(meta),version=subprocess.check_output(['blastn','-version'],text=True),
                library_sha256=digest(folder/'library.fa'), queries_sha256=digest(folder/'queries.fa'))
    (folder/'summary.json').write_text(json.dumps(data,sort_keys=True,indent=2)+'\n')


if __name__ == '__main__':
    main()
