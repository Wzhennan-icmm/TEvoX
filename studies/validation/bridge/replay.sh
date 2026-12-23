#!/usr/bin/env bash
# No network, FASTA, genome index, or aligner needed.
set -euo pipefail
v=$1
w=$2
s=studies/validation/bridge
old="$v/old"
mkdir "$w"
(cd "$v" && sha256sum -c SHA256SUMS > /dev/null)
bash "$s/predict.sh" "$v/fly" "$w/real" "$old"
diff -qr "$v/real" "$w/real"
python3 -B "$s/return.py" --baseline "$old" --bridges "$v/fly/bridges.tsv" \
    --calls "new=$w/real/new/calls.tsv" --calls "direct=$w/real/direct/calls.tsv" \
    --calls "bridge_only=$w/real/bridge_only/calls.tsv" --replay "$v/return/real" --output "$w/returned"
for file in "$w/returned/"*.tsv; do cmp "$file" "$v/return/real/$(basename "$file")"; done
for level in path three four; do
    python3 -B scripts/tevox_bridge_check.py --templates "$old/baseline/short/calls.tsv" \
        --templates "$old/baseline/indels/calls.tsv" --calls "$w/real/new/calls.tsv" \
        --bridges "$v/fly/bridges.tsv" --replay "$v/recheck" --level "$level" --output "$w/$level"
    cmp "$w/$level/calls.tsv" "$w/returned/new.$level.tsv"
done
for file in "$w/path/"*.tsv; do cmp "$file" "$v/recheck/$(basename "$file")"; done
python3 -B "$s/phylogeny.py" --base "$old/study" --returned "$w/returned" --output "$w/trees"
diff -qr "$v/trees" "$w/trees"
bash "$s/te_replay.sh" "$v/te" "$w/te"
bash "$s/blind_replay.sh" "$v/blind" "$w/blind"
bash "$s/blind_stress.sh" "$v/blind/stress" "$w/blind/stress" --replay
for arm in returns returns_base; do
    bash "$s/blind_return.sh" "$v/blind/$arm" "$w/blind/$arm" --replay
done
echo "Bridge study replay complete"
