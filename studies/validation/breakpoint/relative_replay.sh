#!/usr/bin/env bash
set -euo pipefail
v=${1:?relative archive}
out=${2:?new output}
s=$(dirname "$0")
python3 -B "$s/relative.py" score "$v" "$out"
for file in placement ends coverage blocks rivals union;do
    cmp "$v/$file.tsv" "$out/$file.tsv"
done
