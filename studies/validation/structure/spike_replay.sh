#!/bin/bash
set -euo pipefail
s=$(dirname "$0")
mkdir "$2"
python3 -B "$s/spike.py" score "$1" "$2"
for name in hits audit; do
    gzip -t "$1/$name.tsv.gz" "$2/$name.tsv.gz"
    cmp <(gzip -dc "$1/$name.tsv.gz") <(gzip -dc "$2/$name.tsv.gz")
done
for name in masks summary evidence detail metrics diagnostics; do
    cmp "$1/$name.tsv" "$2/$name.tsv"
done
echo "Spike replay passed"
