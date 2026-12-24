#!/usr/bin/env bash
set -euo pipefail
base=${1:?scratch root}
d=${2:?new output directory}
s=$(dirname "$0")
python3 -B "$s/relative.py" align "$base" "$base/a17/focus" "$d"
python3 -B "$s/relative.py" features "$base" "$base/a17/split/marina_copies.fa" "$d"
python3 -B "$s/relative.py" score "$d" "$d"
