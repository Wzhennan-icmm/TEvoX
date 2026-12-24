"""Independent reciprocal coding audit of the original and held-out spikes."""
from pathlib import Path
from shutil import copyfile
import sys
import spike
import transcripts as tx
import transcripts_rbh as rbh

HOLD_SEED=21918317


def follow(base,first,out):
    out.mkdir(parents=True)
    for name in ('hits.tsv.gz','truth.tsv'):
        copyfile(first/name,out/name)
    rbh.live(base,out)


def hold(base,prior,first,out):
    old={r[2] for r in tx.read(first/'truth.tsv',spike.TRUTH)}
    if len(old)!=48:
        raise ValueError('expected 48 distinct prior genes')
    # Exclusion only affects drawing. Search all of the original mRNAs.
    spike.live(base,prior,out,seed=HOLD_SEED,excluded=old)
    spike.score(out,out)
    if old&{r[2] for r in tx.read(out/'truth.tsv',spike.TRUTH)}:
        raise ValueError('holdout overlap')
    rbh.live(base,out)


if __name__=='__main__':
    {'follow':follow,'hold':hold}[sys.argv[1]](*map(Path,sys.argv[2:]))
