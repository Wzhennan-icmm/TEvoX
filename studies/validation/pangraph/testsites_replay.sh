#!/usr/bin/env bash
set -euo pipefail
s=$(cd "$(dirname "$0")" && pwd)
src=$1
out=$2
mkdir "$out"
python3 -B "$s/testsites_score.py" "$src" "$out"
for file in summary transfer copies joins; do
    cmp "$src/$file.tsv" "$out/$file.tsv"
done
echo 'Paired-arm and copy diagnostics matched.'
