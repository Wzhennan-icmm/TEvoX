#!/usr/bin/env bash
set -euo pipefail
s=$(cd "$(dirname "$0")" && pwd)
mkdir "$2"
python3 -B "$s/illumina_score.py" calls "$1" "$2"
for t in kept junctions host_kept; do cmp "$1/$t.tsv" "$2/$t.tsv"; done
echo 'Illumina fragment and start-collapsed junction evidence reproduced.'
