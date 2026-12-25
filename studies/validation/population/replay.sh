#!/usr/bin/env bash
set -euo pipefail
s=$(cd "$(dirname "$0")" && pwd)
in=$1
out=$2
if [[ -f "$in/SHA256SUMS" ]]; then (cd "$in" && sha256sum -c --quiet SHA256SUMS); fi
mkdir "$out"
for stage in host pao sample illumina extra; do
    bash "$s/${stage}_replay.sh" "$in/$stage" "$out/$stage"
done
for stage in controls holdout; do
    python3 -B "$s/controls.py" replay "$in/$stage" "$out/$stage"
    for t in observations counts loci metrics; do
        cmp "$in/$stage/$t.tsv" "$out/$stage/$t.tsv"
    done
done
python3 -B "$s/score.py" "$in/reads" "$out/reads"
python3 -B "$s/association.py" "$in/reads" "$out/reads"
python3 -B "$s/links.py" replay "$in" "$out/reads"
python3 -B "$s/retype.py" replay "$in" "$out/bases"
python3 -B "$s/batch_score.py" "$in" "$out/batch"
python3 -B "$s/retype.py" repeat_score "$in" "$out/repeat_bases"
python3 -B "$s/cross.py" score "$in" "$out/bases"
python3 -B "$s/overview.py" "$out"
for t in focus reads/main/{counts,loci,observations} reads/{sensitivity,association,linked} \
       bases/{confirmation,reciprocal,cross} repeat_bases/{confirmation,reciprocal} batch/{counts,loci,observations,runs,linked}; do
    cmp "$in/$t.tsv" "$out/$t.tsv"
done
echo 'Reproduced all sample, host, read, repeat and control decisions.'
