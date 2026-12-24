"""Exploratory sensitivity check with one multiplicity adjustment across all tiers."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import subprocess
import sys
import tempfile
from focus import read, write
from tevox_ultrashort import replay


def main(genome, lib, fam, strict, out):
    # Seeding uses only locus IDs, never shard or panel indices.
    seen = read(strict/'features.tsv')
    known = {r['locus_id'] for r in seen}
    samples = [r for arm in (genome, genome/'rescue') for r in read(arm/'alleles.tsv')
               if r['locus_id'] not in known]
    def run(i):
        with tempfile.TemporaryDirectory() as tmp:
            t = Path(tmp)
            batch = [r.values() for r in samples if int(r['locus_id'][1:])%2 == i]
            write(t/'a.tsv', list(samples[0]), batch)
            subprocess.run([sys.executable,'-B','scripts/tevox_ultrashort.py','--deep',
                            '--alleles',t/'a.tsv','--library',lib/'library.fa',
                            '--exclude-refs',lib/'exclude.txt','--families',fam/'members.tsv',
                            '--output',t/'search'],check=True)
            return read(t/'search/features.tsv')
    with ThreadPoolExecutor(2) as pool:
        full = seen + sum(pool.map(run, (0,1)), [])
    out.mkdir()
    for r in full:
        r['n_loci'] = len(full)
    write(out/'features.tsv',list(seen[0]),[r.values() for r in sorted(full,key=lambda r:r['locus_id'])])
    print(replay(out))


if __name__ == '__main__':
    main(*map(Path,sys.argv[1:]))
