#!/usr/bin/env bash
# No simulation label files are read in this step.
set -euo pipefail
in=$1
out=$2
mkdir -p "$out"
panel=(--templates "$in/templates.tsv" --bridges "$in/bridges.tsv")
direct=(--direct "Z=$in/Z.k15.paf.gz" --direct "Z=$in/Z.k11.paf.gz")
more=()
for g in U V; do more+=(--direct "$g=$in/$g.k15.paf.gz" --direct "$g=$in/$g.k11.paf.gz"); done
single=()
multi=()
if [[ ${3:-} == --replay ]]; then
    single=(--replay "$in/single")
    multi=(--replay "$in/multi")
    data=$in
else
    for g in A B C D M N P Z; do single+=(--fasta "$g=$in/fasta/$g.fa"); done
    multi=("${single[@]}" --fasta "U=$in/fasta/U.fa" --fasta "V=$in/fasta/V.fa")
    data=$out
fi
driver=(python3 -B scripts/tevox_multihop.py "${panel[@]}" --groups "$in/groups.tsv" --jobs 1)
"${driver[@]}" --stage Z "${direct[@]}" "${single[@]}" --output "$out/single"
# Independent historical one-stage projection and check on exactly the same alignments.
baseline="$data/single/stage1"
python3 -B scripts/tevox_bridge.py "${panel[@]}" --groups "$baseline/groups.tsv" "${direct[@]}" \
    --via "Z=$baseline/forward/Z.bridge.paf" --output "$out/base-forward"
python3 -B scripts/tevox_bridge_check.py "${panel[@]}" --calls "$out/base-forward/calls.tsv" \
    --replay "$baseline/return" --output "$out/base"
"${driver[@]}" --stage U,V --stage Z "${more[@]}" "${direct[@]}" "${multi[@]}" --output "$out/multi"
