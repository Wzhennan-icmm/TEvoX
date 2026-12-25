#!/usr/bin/env bash
set -euo pipefail
s=$(cd "$(dirname "$0")" && pwd)
in=$1
out=$2
if [[ -f "$in/SHA256SUMS" ]]; then (cd "$in" && sha256sum -c --quiet SHA256SUMS); fi
mkdir "$out"
for stage in family orth nest; do
    bash "$s/${stage}_replay.sh" "$in/$stage" "$out/$stage"
done
python3 -B "$s/assay.py" replay "$in/assay" "$out/assay"
for table in summary representatives alignments metrics; do
    cmp "$in/assay/$table.tsv" "$out/assay/$table.tsv"
done
runs=(SRR12277927 SRR10523781)
python3 -B "$s/read_score.py" "$in" "$out/reads" "${runs[@]}"
for part in tips lengths; do
    python3 -B "$s/$part.py" "$in/reads" "$out/reads" "${runs[@]}"
done
cmp "$in/reads/evidence.tsv" "$out/reads/evidence.tsv"
for run in "${runs[@]}"; do
    for table in summary representatives alignments tips positions disagreements; do
        cmp "$in/reads/$run/$table.tsv" "$out/reads/$run/$table.tsv"
    done
done
python3 -B "$s/zmw.py" "$in/reads" "$out/reads"
cmp "$in/reads/zmw.tsv" "$out/reads/zmw.tsv"
python3 -B "$s/isolated.py" "$in/reads" "$out/reads"
for table in tips positions representatives; do
    cmp "$in/reads/SRR10523781/isolated_$table.tsv" "$out/reads/SRR10523781/isolated_$table.tsv"
done
python3 -B "$s/joint.py" "$out"
cmp "$in/focus.tsv" "$out/focus.tsv"
echo 'All family, mapping, read and per-base decisions reproduced.'
