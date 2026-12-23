#!/usr/bin/env bash
# From the release root, supply the relic input directory and a new output path.
set -euo pipefail
v=$1
out=$2
s=studies/validation/multihop
mkdir "$out"
for panel in positive split shuffle discordant old replicas extra;do
    python3 -B scripts/tevox_relic.py --pairs "$v/$panel-pairs.tsv" \
        --exclude-refs "$v/excluded.txt" --hsps "$v/$panel/hsps.tsv" --output "$out/$panel"
    diff -qr "$v/$panel" "$out/$panel"
done
python3 -B "$s/relic_score.py" "$v" "$out"
python3 -B "$s/relic_copy.py" "$v/copy" "$out"
python3 -B "$s/relic_context.py" "$v/copy" "$out"
python3 -B "$s/relic_rank.py" "$v" "$out" "$out/rank.tsv"
python3 -B "$s/relic_boundary.py" "$v" "$out/boundary.tsv"
python3 -B "$s/relic_target.py" "$v/copy" "$out/target.tsv"
if [ -f "$v/whole.tsv" ];then
    python3 -B "$s/relic_wga.py" "$v/copy" "$out/whole.tsv"
    cmp "$v/whole.tsv" "$out/whole.tsv"
fi
for sample in rank boundary core target context evaluation summary strata priority extra-review copy-overview copy-leads;do
    cmp "$v/$sample.tsv" "$out/$sample.tsv"
done
echo "Relic and host checks reproduced"
