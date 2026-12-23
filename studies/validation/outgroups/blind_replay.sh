#!/usr/bin/env bash
# Run on the archived PAFs without minimap2. An optional third argument
# limits reconstruction to a single panel, e.g. B.
set -euo pipefail
s=$(dirname "$0")
archive=$1
out=$2
mkdir -p "$out"
for panel in ${3:-A B C}; do
    case "$panel" in A|B|C) ;; *) echo "invalid panel" >&2; exit 1 ;; esac
    run=$out/$panel
    mkdir "$run"
    cp -R "$archive/$panel/input" "$archive/$panel/k11" "$archive/$panel/k15" "$run/"
    for method in old local distal; do
        python3 -B "$s/blind_predict.py" "$run" "$method" "$run/$method"
    done
    python3 -B "$s/blind_score.py" "$run" "$run/scored"
    diff -qr "$archive/$panel/scored" "$run/scored"
done
