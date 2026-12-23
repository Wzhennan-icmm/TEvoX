"""Recover unobserved ancestral flanks in A coordinates by replaying the simulation."""
import argparse
import csv
import gzip
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from random import Random

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'multihop'))
import blind_generate as sim
from tevox_locate import fasta_records


def ancestral_track(rng, bases, ancestor):
    """Reproduce small_indels without advancing the original RNG."""
    copy = Random(0)
    copy.setstate(rng.getstate())
    for i in sorted(copy.sample(range(28,len(bases)-20),copy.randint(5,13)),reverse=True):
        if copy.random() < .5:
            bases = bases[:i] + bases[i+1:]
            ancestor = ancestor[:i] + ancestor[i+1:]
        else:
            bases = bases[:i] + copy.choice('ACGT') + bases[i:]
            ancestor = ancestor[:i] + '-' + ancestor[i:]
    return bases, ancestor


def record(panel, original, output):
    """Use the unmodified generator with interceptors for its intermediate states."""
    mutation, edits = sim.mutate, sim.small_indels
    index = -1
    root = None
    tracks = []
    seeds = dict(sim.SEEDS)
    seeds.update(D=5317823, E=7712567)

    def capture_root(rng, parent, *args):
        nonlocal index, root
        index += 1
        # Two internal edges, then the ten genomes of this simulated locus.
        if index%12 == 0:
            root = parent
        return mutation(rng, parent, *args)

    def capture_edits(rng, seq):
        # The first leaf of each locus is A. Its unflipped left flank runs
        # outward from the junction and is reversed when forming its contig.
        if index%12 != 2:
            return edits(rng, seq)
        side = len(tracks)%2
        changed, truth = ancestral_track(rng, seq, root[2*side])
        if changed != edits(rng, seq):
            raise ValueError('edit trace failed to reproduce sequence')
        tracks.append((changed[:1200], truth[:1200]))
        return changed

    model = panel if panel in 'AB' else 'C'
    prior_seed = sim.SEEDS[model]
    try:
        sim.SEEDS[model] = seeds[panel]
        sim.mutate, sim.small_indels = capture_root, capture_edits
        with TemporaryDirectory(dir=output.parent) as tmp:
            run = Path(tmp)/'replica'
            sim.generate(run, model)
            if (run/'inputs.sha256').read_bytes() != (original/'inputs.sha256').read_bytes():
                raise ValueError('regeneration failed the input digest comparison')
            anchor = {name.split('.')[0]:(seq[:1200]+seq[-1200:]).decode()
                      for name,seq in fasta_records(run/'original.fa') if name.endswith('.A')}
    finally:
        sim.mutate, sim.small_indels = mutation, edits
        sim.SEEDS[model] = prior_seed
    if index+1 != len(anchor)*12 or len(tracks) != len(anchor)*2:
        raise ValueError('simulation structure changed')
    with gzip.GzipFile(str(output),'xb',mtime=0) as f:
        f.write(b'locus_id\tanchor\tinner_root\n')
        for i in range(len(anchor)):
            locus = f'L{i:05d}'
            bases, expected = [tracks[2*i][k][::-1]+tracks[2*i+1][k] for k in (0,1)]
            if bases != anchor[locus] or len(expected) != 2400:
                raise ValueError('A alignment does not match the query orientation')
            f.write(f'{locus}\t{bases}\t{expected}\n'.encode())


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('panel', choices='ABCDE')
    p.add_argument('original', type=Path)
    p.add_argument('output', type=Path)
    a = p.parse_args()
    record(a.panel, a.original, a.output)
