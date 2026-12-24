#!/usr/bin/env bash
# Recompute all assembly, mapping, transfer, family and synthesis decisions.
set -euo pipefail
v=$1
w=$2
s=studies/validation/reconstruction
mkdir "$w"
(cd "$v" && sha256sum -c SHA256SUMS >/dev/null)
for method in alias mosaic micro empty; do
    bash "$s/${method}_replay.sh" "$v/$method" "$w/$method"
done
python3 -B "$s/controls.py" "$w/controls" "$v/controls"
cmp "$w/controls/scores.tsv" "$v/controls/scores.tsv"
for mode in raw canonical; do
    diff -qr "$w/controls/$mode" "$v/controls/$mode"
done
for mode in canonical new; do
    bash "$s/project.sh" "$v" "$w" "$mode"
    while IFS= read -r -d '' f; do
        cmp "$f" "$v/${f#"$w/"}"
    done < <(find "$w/$mode" -name '*.tsv' -print0)
done
python3 -B scripts/tevox_concordance.py --left "elegans=$w/canonical/combined.tsv" \
    --right "elegans2=$w/new/combined.tsv" --replay "$v/concordance" --output "$w/concordance"
diff -qr "$w/concordance" "$v/concordance"
bash "$s/carriers.sh" "$v" "$w/carriers"
while IFS= read -r -d '' f;do
    cmp "$f" "$v/${f#"$w/"}"
done < <(find "$w/carriers" -name '*.tsv' -print0)
python3 -B scripts/tevox_mosaic.py --replay "$v/extended" --output "$w/extended"
diff -qr "$w/extended" "$v/extended"
mkdir "$w/splice"
python3 -B "$s/splice.py" score "$v/splice" "$w/splice"
cmp "$w/splice/splice.tsv" "$v/splice/splice.tsv"
for folder in inputs trees alternate middle real evidence;do cp -R "$v/$folder" "$w/"; done
python3 -B "$s/compare.py" "$w" "$w/comparison"
diff -qr "$v/comparison" "$w/comparison"
python3 -B "$s/integrate.py" "$w" "$w/integrated"
diff -qr "$v/integrated" "$w/integrated"
python3 -B "$s/return_extra.py" "$v" "$w"
cmp "$v/returns.tsv" "$w/returns.tsv"
echo 'TEvoX alpha.15 reproduced'
