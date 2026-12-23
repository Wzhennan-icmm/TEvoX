"""Reproduce the paired ancient-fragment challenge and nine-library rescreen."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import itertools
import json
from pathlib import Path
import random
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT/'scripts'), str(ROOT/'studies/validation/references')]
import tevox_ancient as ancient
from library import EXCLUDED, digest, emit, read
from prepare import candidates

SEED = 801624
BASES = b'ACGT'


def excluded(sources, results, library):
    blocked = set()
    labels = set()
    for r in read(ROOT/'studies/validation/references/library_files.tsv'):
        if not r['path'].endswith('.txt.gz'):
            continue
        path = sources/r['path']
        if digest(path) != r['sha256']:
            raise ValueError('metadata digest mismatch')
        with gzip.open(path, 'rt') as stream:
            for entry in csv.DictReader(stream, delimiter='\t'):
                name = path.name[:-7] + '.' + entry['Name'] + '#' + entry['Family']
                labels.add(name)
                if any(EXCLUDED.search(x) for x in [name, *(entry['Sub-'+k] for k in ('80','90','95'))]):
                    blocked.add(name)
    if labels != set(library):
        raise ValueError('reference labels differ')
    for r in read(results/'hits.tsv'):
        if r['strong'] == '1' and r['qseqid'].startswith(('TART_DV.', 'DNAREP1_DM.')):
            blocked.add(r['sseqid'])
    return blocked


def reverse(s):
    return s.translate(bytes.maketrans(BASES, b'TGCA'))[::-1]


def shuffle(seq, rng):
    """A randomized Eulerian trail preserves the directed dinucleotide counts."""
    edges = defaultdict(list)
    for a, b in zip(seq, seq[1:]):
        edges[a].append(b)
    for links in edges.values():
        rng.shuffle(links)
    stack = [seq[0]]
    result = bytearray()
    while stack:
        links = edges[stack[-1]]
        if links:
            stack.append(links.pop())
        else:
            result.append(stack.pop())
    return bytes(result[::-1])


def simulations(library, blocked, old, queries):
    rng = random.Random(SEED)
    eligible = [name for name, seq in library.items()
                if name not in blocked and len(seq) >= 245 and b'N' not in seq]
    refs = iter(rng.sample(eligible, 192))

    def mutate(seq, p):
        return bytes(rng.choice([x for x in BASES if x != b]) if rng.random() < p else b for b in seq)

    positives, truth = {}, {}
    for i, (rate, n, _) in enumerate(itertools.product((20,25,30,35), (115,145,185,245), range(12))):
        ref = next(refs)
        seq = library[ref]
        start = rng.randrange(len(seq)-n+1)
        base = bytearray(mutate(seq[start:start+n], rate/100))
        del base[rng.randrange(n)]
        base.insert(rng.randrange(n), rng.choice(BASES))
        key = f'pos{i:03d}'
        truth[key] = (ref, rate, n)
        positives[key] = mutate(base, .03), reverse(mutate(base, .03))
    shuffled = {}
    for key, (a, _) in old.items():
        for i in range(4):
            seq = shuffle(queries[a], rng)
            shuffled[f'null{key}.{i}'] = seq, reverse(seq)
    discordant = {}
    for i, ref in enumerate(rng.sample([r for r in eligible if len(library[r]) >= 600], 48)):
        seq = library[ref]
        discordant[f'ends{i:02d}'] = seq[:145], reverse(seq[-145:])
    return positives, truth, shuffled, discordant


def baseline(folder, query, size, blocked):
    fmt = '6 qseqid sseqid qlen qstart qend evalue pident'
    cmd = ['blastn', '-task','blastn', '-word_size','7', '-dust','yes', '-evalue','0.001',
           '-max_target_seqs', str(size), '-num_threads','1', '-db', str(folder/'db'),
           '-query',str(query), '-outfmt',fmt]
    rows = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, check=True).stdout
    hits = defaultdict(set)
    for row in rows.splitlines():
        key, ref, n, start, end, evalue, identity = row.split()
        if (ref not in blocked and float(evalue) <= 1e-8 and float(identity) >= 70
                and (abs(int(end)-int(start))+1)/int(n) >= .60):
            hits[key].add(ref)
    return hits


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('results','sources','output'):
        parser.add_argument('--'+name, type=Path, required=True)
    parser.add_argument('--scanner', type=Path, default=ancient.SCANNER)
    args = parser.parse_args()
    folder = args.output
    folder.mkdir(parents=True)
    results = args.results
    metadata = json.loads((results/'summary.json').read_text())
    for kind in ('library', 'queries'):
        if digest(results/(kind+'.fa')) != metadata[kind+'_sha256']:
            raise ValueError(kind+' digest mismatch')
    library = ancient.sequences(results/'library.fa')
    queries = ancient.sequences(results/'queries.fa')
    blocked = excluded(args.sources, results, library)
    (folder/'excluded.txt').write_text(''.join(ref+'\n' for ref in sorted(blocked)))
    old, replicas = {}, {}
    for locus in candidates():
        old[locus] = (locus+'.Dyak.droYak2', locus+'.Dere.droEre1')
        for a, b in [('GCA_047112585', 'GCA_047116545'), ('GCF_016746365', 'GCF_003286155')]:
            ids = locus+'.Dyak.'+a, locus+'.Dere.'+b
            if all(key in queries for key in ids):
                replicas[locus+'.'+a[:3]] = ids
    summary = dict(seed=SEED, records=len(library), blocked=len(blocked),
                   version=ancient.VERSION, blastn=subprocess.check_output(['blastn','-version'], text=True),
                   library=metadata['library_sha256'], queries=metadata['queries_sha256'],
                   design=digest(Path(__file__).with_name('detector-design.md')))

    def assess(label, pairs, data):
        print(label, len(pairs), flush=True)
        emit(folder/(label+'-pairs.tsv'), ancient.HEADER, ([k,*ids] for k,ids in pairs.items()))
        rows = list(ancient.screen(library, data, pairs, blocked, args.scanner.resolve()))
        emit(folder/(label+'.tsv'), ancient.COLUMNS, (row for row, _ in rows))
        summary[label] = dict(status=Counter(row[3] for row,_ in rows), cutoff=rows[0][0][6])
        return {row[0]: passing if row[3] == 'REVIEW' else set() for row,passing in rows}

    assess('old', old, queries)
    assess('replicas', replicas, queries)
    positives, truth, shuffled, discordant = simulations(library, blocked, old, queries)
    for label, panel in [('positive', positives), ('discordant', discordant), ('shuffle', shuffled)]:
        pairs = {k:(k+'.a',k+'.b') for k in panel}
        data = {name:seq for k,ids in pairs.items() for name,seq in zip(ids,panel[k])}
        fa = folder/(label+'.fa')
        with fa.open('xb') as out:
            for name,seq in data.items():
                out.write(b'>'+name.encode()+b'\n'+seq+b'\n')
        leads = assess(label, pairs, data)
        hits = baseline(results, fa, len(library), blocked)
        counts, rows = defaultdict(Counter), []
        for k, (a,b) in pairs.items():
            source, rate, n = truth.get(k, ('.','negative',len(data[a])))
            prior, new = hits[a] & hits[b], leads[k]
            if k in truth:
                x, y = source in prior, source in new
            else:
                x, y = bool(prior), bool(new)
            counts[rate].update(dict(total=1, blast=int(x), detector=int(y), either=int(x or y),
                                     blast_only=int(x and not y), detector_only=int(y and not x),
                                     detector_wrong_only=int(bool(new) and not y)))
            rows.append([k,source,rate,n,int(x),int(y),len(prior),len(new)])
        emit(folder/(label+'-calls.tsv'), ['pair','reference','rate','length','blast','detector',
                                         'blast_leads','detector_leads'], rows)
        summary[label].update(counts=counts, digest=digest(fa))
    (folder/'report.json').write_text(json.dumps(summary, sort_keys=True, indent=2)+'\n')


if __name__ == '__main__':
    main()
