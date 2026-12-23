#!/usr/bin/env bash
# Run after blind_replay.sh using its output, the supplemental archive and a new directory.
set -euo pipefail
s=$(dirname "$0")
original=$1
supplement=$2
out=$3
mkdir -p "$(dirname "$out")"
mkdir "$out"
in="$supplement/D"
dest="$out/D"
python3 -B "$s/blind_archive.py" unpack "$in" "$out/inputs/D"
bash "$s/blind_predict.sh" "$out/inputs/D" "$dest" --replay
for model in single multi base base-forward; do
    while IFS= read -r -d '' file; do
        cmp "$file" "$dest/${file#"$in"/}"
    done < <(find "$in/$model" -name '*.tsv' -print0)
done
cp "$in/truth.tsv" "$dest/truth.tsv"
for panel in A B C D; do
    root=$original
    if [[ "$panel" == D ]]; then root=$out; fi
    python3 -B scripts/tevox_relay.py --run "$root/$panel/multi" \
        --groups "$root/inputs/$panel/groups.tsv" --output "$out/$panel/relay"
    diff -qr "$supplement/$panel/relay" "$out/$panel/relay"
done
python3 -B "$s/blind_relay_score.py" "$original" "$out" "$out" "$out/scored"
diff -qr "$supplement/scored" "$out/scored"
echo "Supplemental relay simulation replay verified"
