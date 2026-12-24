#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
src=${1:?usage: prospect_replay.sh bundle newout}
out=${2:?missing newout}
mkdir -p "$out"
if [[ "$src" -ef "$out" ]]; then
    echo 'Replay output must differ from the evidence folder.' >&2
    exit 1
fi
python3 -B "$here/prospect_score.py" "$src" "$out"
for name in hits return relatives hosts windows holdout; do
    cmp "$src/$name.tsv" "$out/$name.tsv"
done
