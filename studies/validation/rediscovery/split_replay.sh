#!/usr/bin/env bash
# Input is the compact alignment directory. No FASTA, BLAST or mapper is needed.
set -euo pipefail
s=$(dirname "$0")
d=$1
out=$2
mkdir -p "$out"
python3 -B "$s/split.py" stage "$d" "$out"
python3 -B "$s/split_score.py" score "$d" "$out"
