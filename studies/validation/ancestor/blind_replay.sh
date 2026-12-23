#!/usr/bin/env bash
# Replay terminal projection, reciprocal selection and scoring from archived alignments.
set -euo pipefail
s=studies/validation/ancestor
archive=$1
dest=$2
mkdir "$dest"
for p in A B C D E; do
    src=$archive/$p
    out=$dest/$p
    mkdir "$out"
    python3 -B scripts/tevox_relay.py --run "$src/multi" --groups "$src/groups.tsv" --output "$out/relay"
    diff -qr "$src/relay" "$out/relay"
    for arm in prediction tip; do
        bash "$s/blind_predict.sh" "$src" "$out/$arm" --replay "$arm"
        while IFS= read -r -d '' file; do
            cmp "$file" "$out/${file#"$src"/}"
        done < <(find "$src/$arm" -name '*.tsv' -print0)
    done
done
python3 -B "$s/blind_metrics.py" "$archive" "$dest/scored"
diff -qr "$archive/scored" "$dest/scored"
echo "Ancestral projections, pivot control and simulations reproduced"
