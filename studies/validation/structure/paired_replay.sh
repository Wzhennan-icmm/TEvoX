#!/usr/bin/env bash
set -euo pipefail
s=$(dirname "$0")
v=$1
out=$2
bash "$s/spike_replay.sh" "$v/hold" "$out/hold"
bash "$s/spike_pairs_replay.sh" "$v/follow" "$out/follow"
bash "$s/spike_pairs_replay.sh" "$v/hold" "$out/hold_pairs"
cmp <(gzip -dc "$v/follow/hits.tsv.gz") <(gzip -dc "$out/spike/hits.tsv.gz")
python3 -B "$s/paired.py" "$v" "$out"
cmp "$v/paired/metrics.tsv" "$out/paired/metrics.tsv"
for p in real pilot blind; do
    for t in orthologs masks evidence summary; do
        cmp "$v/paired/$p/$t.tsv" "$out/paired/$p/$t.tsv"
    done
    if [[ "$p" != real ]]; then
        cmp "$v/paired/$p/changes.tsv" "$out/paired/$p/changes.tsv"
    fi
done
