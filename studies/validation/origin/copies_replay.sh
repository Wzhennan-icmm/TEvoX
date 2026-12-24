#!/usr/bin/env bash
# Replay from non-sequence hit features. No genome, index or library is required.
set -euo pipefail
s=$(dirname "$0")
mkdir "$2"
python3 -B "$s/copies.py" score "$1" "$2"
python3 -B "$s/copies_focus.py" score "$1" "$2"
for f in report controls focus-summary; do
    cmp "$1/$f.tsv" "$2/$f.tsv"
done
