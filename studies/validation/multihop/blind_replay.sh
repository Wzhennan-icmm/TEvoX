#!/usr/bin/env bash
# From the source root, pass the archived blind/ folder and a fresh destination.
set -euo pipefail
s=$(dirname "$0")
archive=$1
out=$2
mkdir -p "$(dirname "$out")"
mkdir "$out"
for panel in A B C; do
    in="$archive/$panel"
    dest="$out/$panel"
    python3 -B "$s/blind_archive.py" unpack "$in" "$out/inputs/$panel"
    bash "$s/blind_predict.sh" "$out/inputs/$panel" "$dest" --replay
    for model in single multi base base-forward; do
        while IFS= read -r -d '' file; do
            cmp "$file" "$dest/${file#"$in"/}"
        done < <(find "$in/$model" -name '*.tsv' -print0)
    done
    cp "$in/truth.tsv" "$dest/truth.tsv"
done
python3 -B "$s/blind_score.py" "$out" "$out/scored"
diff -qr "$archive/scored" "$out/scored"
echo "Multi-hop simulation replay verified"
