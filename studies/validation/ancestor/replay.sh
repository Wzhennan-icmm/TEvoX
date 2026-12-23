#!/usr/bin/env bash
# Compare all recorded predictions, including failures and review-only outcomes.
set -euo pipefail
v=$1
w=$2
s=studies/validation/ancestor
mkdir "$w"
(cd "$v" && sha256sum -c SHA256SUMS >/dev/null)
for mode in middle real long alternate; do
    bash "$s/project.sh" "$v" "$w" "$mode"
    while IFS= read -r -d '' f; do
        cmp "$f" "$v/${f#"$w/"}"
    done < <(find "$w/$mode" -name '*.tsv' -print0)
done
cp -R "$v/inputs" "$v/chain" "$v/aliases.tsv" "$w/"
python3 -B "$s/fit.py" "$w" "$w/trees"
diff -qr "$w/trees" "$v/trees"
python3 -B "$s/sensitivity.py" "$w" "$w/sensitivity"
diff -qr "$w/sensitivity" "$v/sensitivity"
python3 -B "$s/tight.py" "$w" "$w/tight"
diff -qr "$w/tight" "$v/tight"
for name in genome indels denovo blind; do
    bash "$s/${name}_replay.sh" "$v/$name" "$w/$name"
done
# Require originals used by the joint audit to match the regenerated tables.
cmp "$v/denovo/gaps/families.tsv" "$w/denovo/gaps/families.tsv"
cmp "$v/indels/outgroups.tsv" "$w/indels/outgroups.tsv"
python3 -B "$s/integrate.py" "$w" "$w/evidence"
diff -qr "$w/evidence" "$v/evidence"
echo 'Alpha.14 study reproduced'
