#!/usr/bin/env bash
set -euo pipefail
src=$1
dest=$2
mkdir "$dest"
python3 -B studies/validation/reconstruction/micro.py "$src" "$dest"
cmp "$src/scores.tsv" "$dest/scores.tsv"
echo 'Local window ranks and independent fragment checks reproduced'
