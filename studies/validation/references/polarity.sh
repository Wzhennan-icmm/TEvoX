#!/usr/bin/env bash
# Run from the project root with BLAST+ and minimap2 on PATH.
set -euo pipefail
if [[ $# != 3 ]]; then
    echo 'usage: bash studies/validation/references/polarity.sh FLY_DIR ALPHA8_VALIDATION_DIR NEW_OUTPUT_DIR' >&2
    exit 2
fi
fly=$1
archive=$2
d=$3
s=studies/validation/references
priority="$archive/a8gap/priority.tsv"
candidates="$archive/a8gap/missing.tsv"
pairs="$archive/a8gap/pairs.tsv"
mkdir -p "$(dirname "$d")"
mkdir "$d" "$d/results"
while IFS=$'\t' read -r file role sha md5 url; do
    if [[ "$file" == file ]]; then continue; fi
    curl --retry 2 -fsSL "$url" -o "$d/$file"
    echo "$sha  $d/$file" | sha256sum -c -
done < "$s/polarity_inputs.tsv"
python3 -B "$s/polarity_genes.py" --priority "$priority" --candidates "$candidates" \
    --data "$d" --output "$d/results/genes.tsv"
primary=(dm6 droSim1 droSec1 droAna2 santomea teissieri orena eugracilis takahashii suzukii)
extra=(biarmipes elegans ficusphila)
for mode in direct supplement; do
    input=$priority
    flags=()
    targets=("${primary[@]}")
    if [[ $mode = supplement ]]; then
        input=$candidates
        flags=(--supplement)
    else
        targets+=("${extra[@]}")
    fi
    discover=(python3 -B "$s/polarity.py" --fly "$fly" --priority "$input" --genomes "$d"
              --output "$d/$mode" "${flags[@]}")
    "${discover[@]}"
    for g in "${targets[@]}"; do
        "${discover[@]}" --species "$g"
    done
    python3 -B "$s/polarity_score.py" --priority "$input" --pairs "$pairs" \
        --hits "$d/$mode" --output "$d/results/$mode" "${flags[@]}"
done
python3 -B "$s/polarity_score.py" --priority "$priority" --pairs "$pairs" \
    --hits "$d/direct" --additional --output "$d/results/additional"
python3 -B "$s/polarity_flanks.py" --fly "$fly" --priority "$priority" \
    --genomes "$d" --output "$d/flanks"
python3 -B "$s/polarity_distal.py" --direct "$d/results/direct" \
    --flanks "$d/flanks" --output "$d/results/distal"
python3 -B "$s/polarity_distal.py" --direct "$d/results/additional" \
    --flanks "$d/flanks" --output "$d/results/additional-distal" --additional
