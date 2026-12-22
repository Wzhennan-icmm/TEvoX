#!/usr/bin/env python3
"""Fetch UCSC assemblies and produce independent syntenic primate panels."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
from pathlib import Path
import struct
import subprocess

SPECIES = "hg38 panTro6 gorGor6 ponAbe3 rheMac10 papAnu4 calJac4".split()
BASE = "https://hgdownload.soe.ucsc.edu/goldenPath/"
ARCHIVE = Path(__file__).resolve().parent / 'results'


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(4 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def write(path, data):
    path.write_text(json.dumps(data, indent=2, sort_keys=True) + '\n')


def fetch(job):
    dest, url = job
    if not dest.exists():
        tmp = dest.with_suffix(dest.suffix + ".part")
        subprocess.run(['curl', '-fsSL', '--max-time', '600', '--retry', '2',
                        '-o', str(tmp), url], check=True)
        if tmp.stat().st_size < 1024:
            raise ValueError('truncated download ' + url)
        tmp.replace(dest)
    record = dict(url=url, bytes=dest.stat().st_size, sha256=digest(dest))
    print(dest.name, record['bytes'], record['sha256'], flush=True)
    return dest.name, record


def download(root):
    root.mkdir(parents=True, exist_ok=True)
    jobs = []
    for db in SPECIES[1:]:
        name = 'hg38To' + db[0].upper() + db[1:] + '.over.chain.gz'
        jobs.append((root / (db + '.chain.gz'), BASE + 'hg38/liftOver/' + name))
    for db in SPECIES:
        jobs.append((root / (db + '.rmsk.gz'), BASE + db + '/database/rmsk.txt.gz'))
    for db in SPECIES:
        jobs.append((root / (db + '.2bit'), BASE + db + '/bigZips/' + db + '.2bit'))
    with ThreadPoolExecutor(4) as pool:
        records = dict(pool.map(fetch, jobs))
    expected = json.loads((ARCHIVE / 'primate_sources.json').read_text())
    if records != expected:
        changed = sorted(k for k in records.keys() | expected.keys()
                         if records.get(k) != expected.get(k))
        raise ValueError(f'input differs from archived UCSC release: {changed}')
    write(root / 'downloads.json', records)


WIDTH = 5_000_000
CHROMS = ['chr' + str(i) for i in range(1, 21)]
CATEGORIES = {b'LINE', b'LTR', b'SINE', b'DNA', b'RC'}


def chains(path):
    """Map the human anchor to the nearest aligned base on each spanning chain."""
    best, sizes = {}, {}
    active = False
    with gzip.open(path, 'rb') as fh:
        for line in fh:
            if line.startswith(b'chain '):
                active = False
                fields = line.split()
                chrom = fields[2].decode()
                if chrom not in CHROMS:
                    continue
                size = sizes[chrom] = int(fields[3])
                center = size * 72 // 100
                score = int(fields[1])
                t = int(fields[5])
                if (score < 1_000_000 or t > center or int(fields[6]) <= center or
                        int(fields[8]) < WIDTH or score <= best.get(chrom, {}).get('score', 0)):
                    continue
                if fields[4] != b'+':
                    raise ValueError('unexpected target orientation')
                q, strand = int(fields[10]), fields[9].decode()
                active = True
                last = None
            elif active and line.strip():
                step = list(map(int, line.split()))
                n = step[0]
                if t+n > center:
                    distance, pos = max(0, t-center), q + max(0, center-t)
                    if last and last[0] < distance:
                        distance, pos = last
                    if distance <= 100_000:
                        qsize = int(fields[8])
                        if strand == '-':
                            pos = qsize - pos - 1
                        start = max(0, min(pos - WIDTH//2, qsize - WIDTH))
                        best[chrom] = dict(contig=fields[7].decode(), size=qsize,
                                           start=start, end=start+WIDTH, strand=strand,
                                           score=score, chain=fields[12].decode(),
                                           anchor_gap_bp=distance)
                    active = False
                elif len(step) == 3:
                    last = center - (t+n-1), q+n-1
                    t += n + step[1]
                    q += n + step[2]
    return sizes, best


class TwoBit:
    """Read only requested intervals of a local UCSC 2bit version 0 file."""
    def __init__(self, path):
        import numpy as np
        self.f = path.open('rb')
        first = self.f.read(4)
        self.endian = '>' if first == bytes.fromhex('1a412743') else '<'
        if struct.unpack(self.endian+'I', first)[0] != 0x1A412743 or self.uint() != 0:
            raise ValueError(f'unexpected 2bit file {path}')
        n = self.uint()
        self.uint()
        self.offsets = {}
        for _ in range(n):
            name = self.f.read(self.f.read(1)[0]).decode()
            self.offsets[name] = self.uint()
        self.table = np.array([[b'TCAG'[(i >> k) & 3] for k in (6, 4, 2, 0)]
                               for i in range(256)], dtype='uint8')

    def uint(self):
        return struct.unpack(self.endian+'I', self.f.read(4))[0]

    def extract(self, row):
        import numpy as np
        self.f.seek(self.offsets[row['contig']])
        start, end = row['start'], row['end']
        size = self.uint()
        if size != row['size'] or not 0 <= start < end <= size:
            raise ValueError(f'assembly/chain mismatch {row}')
        n = self.uint()
        ns = struct.unpack(self.endian+str(n)+'I', self.f.read(n*4))
        lens = struct.unpack(self.endian+str(n)+'I', self.f.read(n*4))
        self.f.seek(8*self.uint()+4+start//4, 1)
        packed = np.frombuffer(self.f.read((end+3)//4-start//4), dtype='uint8')
        seq = bytearray(self.table[packed].tobytes()[start%4:start%4+end-start])
        for a, length in zip(ns, lens):
            lo, hi = max(start, a), min(end, a+length)
            if hi > lo:
                seq[lo-start:hi-start] = b'N'*(hi-lo)
        if len(seq) != end-start:
            raise ValueError('incomplete sequence')
        return seq


def annotate(root, output, db, regions):
    selected = {}
    beds = {}
    for chrom, row in regions.items():
        intervals = selected.setdefault(row['contig'].encode(), [])
        a, b = row['start'], row['end']
        if any(start < b and a < end for start, end, _ in intervals):
            raise ValueError('overlapping windows for ' + db)
        intervals.append((a, b, chrom))
        beds[chrom] = []
    with gzip.open(root / (db+'.rmsk.gz'), 'rb') as f:
        for i, line in enumerate(f, 1):
            r = line.split(b'\t')
            if r[5] not in selected or r[11] not in CATEGORIES:
                continue
            start, end = int(r[6]), int(r[7])
            if end-start < 80:
                continue
            for a, b, chrom in selected[r[5]]:
                if a <= start and end <= b:
                    family = (r[11] + b'/' + r[12]).decode()
                    beds[chrom].append(f"{row_name(db, chrom)}\t{start-a}\t{end-a}\t{db}_r{i}\t0\t"
                                       f"{r[9].decode()}\t{family}\t{r[11].decode()}\n")
    for chrom, records in beds.items():
        path = output / chrom / (db+'.bed')
        path.write_text(''.join(records))
        regions[chrom].update(te_fragments=len(records), bed_sha256=digest(path))


def row_name(db, chrom):
    return db + '_' + chrom


def prepare(data, output):
    output.mkdir(parents=True, exist_ok=False)
    mapping, sizes = {}, {}
    for db in SPECIES[1:]:
        sizes, mapping[db] = chains(data / (db+'.chain.gz'))
    mapping['hg38'] = {}
    for chrom in CHROMS:
        start = sizes[chrom]*72//100 - WIDTH//2
        mapping['hg38'][chrom] = dict(contig=chrom, size=sizes[chrom], start=start,
                                     end=start+WIDTH, strand='+')
    failed = {k: [db for db in SPECIES if k not in mapping[db]] for k in CHROMS}
    write(output/'missing.json', {k: v for k, v in failed.items() if v})
    for chrom in CHROMS:
        if failed[chrom]:
            for db in SPECIES:
                mapping[db].pop(chrom, None)
            continue
        d = output / chrom
        d.mkdir()
        (d/'genomes.tsv').write_text('genome_id\tfasta\tte_annotation\tmax_locus_copies\n' +
                                    ''.join(f'{db}\t{db}.fa\t{db}.bed\t1\n' for db in SPECIES))
    write(output/'regions.json', mapping)
    for db in SPECIES:
        print('annotating', db, flush=True)
        annotate(data, output, db, mapping[db])
        write(output/'regions.json', mapping)
    for db in SPECIES:
        seq = TwoBit(data/(db+'.2bit'))
        for chrom, row in mapping[db].items():
            bases = seq.extract(row)
            path = output / chrom / (db+'.fa')
            with path.open('wb') as out:
                out.write(('>'+row_name(db, chrom)+'\n').encode())
                for pos in range(0, len(bases), 80):
                    out.write(bases[pos:pos+80]+b'\n')
            row.update(fasta_sha256=digest(path), ns=bases.count(b'N'))
        seq.f.close()
        print('extracted', db, flush=True)
        write(output/'regions.json', mapping)
    if mapping != json.loads((ARCHIVE / 'regions.json').read_text()):
        raise ValueError('new intervals or extracted sequences differ from archive')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--data', type=Path, required=True)
    ap.add_argument('--output', type=Path, required=True)
    args = ap.parse_args()
    download(args.data)
    prepare(args.data, args.output)
