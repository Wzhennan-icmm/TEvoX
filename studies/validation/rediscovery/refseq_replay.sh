#!/bin/bash
# Replay both alignment directions and classify all projected RefSeq features.
set -euo pipefail
src=$1
out=$2
mkdir "$out"
python3 -B "$(dirname "$0")/refseq.py" score "$src" "$out"
python3 -B "$(dirname "$0")/refseq_models.py" score "$src" "$out"
for name in transfer summary counts contexts focus splice models model_counts; do
    cmp "$src/$name.tsv" "$out/$name.tsv"
done
