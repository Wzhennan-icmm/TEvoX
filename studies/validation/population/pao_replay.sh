#!/usr/bin/env bash
set -euo pipefail
s=$(cd "$(dirname "$0")" && pwd)
src=$1
out=$2
mkdir "$out"
python3 -B "$s/pao_ltr.py" score "$src" "$out"
for part in hosts tree quartet spacing; do
    python3 -B "$s/pao_$part.py" "$src" "$out"
done
for tab in nested screen hosts projected trees pairs roots splits quartet votes spacing sensitivity; do
    cmp "$src/$tab.tsv" "$out/$tab.tsv"
done
echo 'Outer repeat boundaries, copy trees, polarities and host competitions matched.'
