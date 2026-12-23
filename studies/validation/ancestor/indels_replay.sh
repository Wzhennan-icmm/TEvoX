#!/usr/bin/env bash
# Regenerate the nominations, filter outcomes and all forward / return decisions from derived inputs.
set -euo pipefail
s=studies/validation/ancestor
d=$1
w=$2
rebuild_indels() {
    local src=$1 dest=$2
    mkdir "$dest"
    python3 -B "$s/indels_pairs.py" "$src" "$dest"
    cmp "$src/candidates.tsv" "$dest/candidates.tsv"
    python3 -B "$s/indels_filter.py" "$src" "$dest"
    for f in screen.tsv main/{positions,pairs}.tsv all/{positions,pairs}.tsv; do
        cmp "$src/$f" "$dest/$f"
    done
}
rebuild_indels "$d" "$w"
rebuild_indels "$d/long" "$w/long"
python3 -B "$s/indels_motifs.py" "$d" "$w"
cmp "$d/context.tsv" "$w/context.tsv"
python3 -B "$s/indels_templates.py" "$d" "$w"
cmp "$d/templates.tsv" "$w/templates.tsv"
args=()
for g in biarmipes suzukii eugracilis takahashii ficusphila elegans santomea orena teissieri droAna2; do
    args+=(--paf "$g=$d/forward/$g.k15.paf.gz")
done
python3 -B scripts/tevox_locate.py --templates "$w/templates.tsv" "${args[@]}" --output "$w/forward"
for f in audit calls distal spans; do cmp "$d/forward/$f.tsv" "$w/forward/$f.tsv"; done
python3 -B scripts/tevox_reciprocal.py --templates "$w/templates.tsv" --calls "$w/forward/calls.tsv" --replay "$d/reciprocal" --output "$w/reciprocal"
for f in queries calls anchors loci summary; do cmp "$d/reciprocal/$f.tsv" "$w/reciprocal/$f.tsv"; done
python3 -B "$s/indels_outgroups.py" "$w" "$w"
cmp "$d/outgroups.tsv" "$w/outgroups.tsv"
echo "Annotation-free insertion screens reproduced"
