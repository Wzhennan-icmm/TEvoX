#!/usr/bin/env bash
set -euo pipefail
v=${1:?archive}
out=${2:?new directory}
s=$(dirname "$0")
python3 -B "$s/bridge.py" "$v" "$out"
for t in brackets markers flanks annotation extra;do
    cmp "$v/$t.tsv" "$out/$t.tsv"
done
