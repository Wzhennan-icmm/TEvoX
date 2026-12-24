#!/bin/bash
# Validate the archive, recompute the decisions and compare every derived output.
set -euo pipefail
s=studies/validation/origin
v=$1
d=$2
(cd "$v" && sha256sum -c SHA256SUMS --quiet)
mkdir "$d"
bash "$s/ultra_replay.sh" "$v/ultra" "$d/ultra"
bash "$s/copies_replay.sh" "$v/copies" "$d/copies"
python3 -B "$s/protein.py" score "$v/protein" "$d/protein"
python3 -B "$s/splice16.py" score "$v/splice" "$d/splice"
python3 -B "$s/splice_models.py" score "$v/splice" "$d/protein" "$d/splice"
python3 -B "$s/history.py" "$d/protein" "$d/splice" "$d/protein"
for exp in recut trim;do
    python3 -B scripts/tevox_mosaic.py --replay "$v/$exp/audit" --output "$d/$exp/audit"
done
python3 -B scripts/tevox_ultrashort.py --replay "$v/recut/search" --output "$d/recut/search"
python3 -B "$s/recut.py" score "$v/recut" "$d/recut"
for mode in single joint;do
    python3 -B scripts/tevox_ultrashort.py --replay "$v/trim/$mode" --output "$d/trim/$mode"
done
cp "$v/trim/"{labels,types,long_hits}.tsv "$d/trim/"
python3 -B "$s/truncate.py" score "$d/trim" "$d/trim"
python3 -B "$s/panel.py" "$v/base" "$d/splice" "$d/copies" "$d/protein" "$d/panel.tsv"
python3 -B scripts/tevox_origin.py --panel "$d/panel.tsv" --groups "$v/base/groups.tsv" \
    --ultrashort "$d/ultra/real" --output "$d/joint"
while IFS= read -r -d '' file; do
    cmp "$file" "$v/${file#"$d/"}"
done < <(find "$d" -type f -name '*.tsv' -print0)
echo 'TEvoX alpha.16 reproduced'
