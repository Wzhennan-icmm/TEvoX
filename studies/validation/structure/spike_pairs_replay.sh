#!/bin/bash
# Same for follow and hold. Baseline hold measurements use spike_replay.sh.
set -euo pipefail
s=$(dirname "$0")
mkdir "$2"
python3 -B "$s/transcripts_rbh.py" score "$1" "$2"
for name in best rbh caution; do
    cmp "$1/$name.tsv" "$2/$name.tsv"
done
echo "Reciprocal coding audit replay passed"
