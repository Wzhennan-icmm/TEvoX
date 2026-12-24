#!/bin/bash
# $1 = saved .../bundle, $2 = new output directory.
set -euo pipefail
s=$(dirname "$0")
mkdir "$2"
python3 -B "$s/transcripts.py" score "$1" "$2"
for name in hits audit; do
    gzip -t "$1/$name.tsv.gz" "$2/$name.tsv.gz"
    cmp <(gzip -dc "$1/$name.tsv.gz") <(gzip -dc "$2/$name.tsv.gz")
done
python3 -B "$s/transcripts_rbh.py" score "$1" "$2"
python3 -B "$s/transcripts_controls.py" score "$1" "$2"
for name in best rbh caution projection; do
    cmp "$1/$name.tsv" "$2/$name.tsv"
done
echo "Spliced transcript replay passed"
