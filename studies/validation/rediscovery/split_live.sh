#!/usr/bin/env bash
# Usage: split_live.sh scratch work members.tsv
set -euo pipefail
scratch=$1
d=$2
s=$(dirname "$0")
bash "$s/split_initial.sh" "$scratch/fly" "$d"
python3 -B "$s/split.py" stage "$d" "$d"
for script in follow blast reverse windows; do
    bash "$s/split_$script.sh" "$scratch" "$d"
done
bash "$s/split_bundle.sh" "$d" "$d/bundle" "$3"
bash "$s/split_replay.sh" "$d/bundle" "$d/result"
