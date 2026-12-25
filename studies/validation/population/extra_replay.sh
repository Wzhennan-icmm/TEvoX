#!/usr/bin/env bash
set -euo pipefail
s=$(cd "$(dirname "$0")" && pwd)
mkdir "$2"
python3 -B "$s/extra_score.py" "$1" "$2"
for t in observations classification; do cmp "$1/$t.tsv" "$2/$t.tsv"; done
