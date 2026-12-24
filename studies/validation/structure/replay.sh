#!/usr/bin/env bash
# Recompute from measured alignment features. No external databases.
set -euo pipefail
if [[ $# -ne 2 ]]; then
    echo "Usage: bash $0 TEvoX-validation NEW_OUTPUT" >&2
    exit 2
fi
s=$(cd "$(dirname "$0")" && pwd)
r=$(cd "$s/../../.." && pwd)
v=$(cd "$1" && pwd)
out=$2
mkdir "$out"
export PYTHONDONTWRITEBYTECODE=1
bash "$s/ancestral_replay.sh" "$v/ancestral" "$out/ancestral"
bash "$s/ancestral_blind_replay.sh" "$v/blind" "$out/blind"
bash "$s/prospect_replay.sh" "$v/prospect" "$out/prospect"
bash "$s/transcripts_replay.sh" "$v/transcripts" "$out/transcripts"
bash "$s/spike_replay.sh" "$v/spike" "$out/spike"
bash "$s/paired_replay.sh" "$v" "$out"
python3 -B "$r/scripts/tevox_purify.py" --replay "$v/purify" --output "$out/purify"
gzip -t "$out/purify/hits.tsv.gz"
cmp <(gzip -dc "$out/transcripts/hits.tsv.gz") <(gzip -dc "$out/purify/hits.tsv.gz")
for name in evidence masks summary; do
    cmp "$v/purify/$name.tsv" "$out/purify/$name.tsv"
done
for lib in original clean; do
    for panel in real trim recut genome strict; do
        arm=screen/$lib/$panel
        python3 -B "$r/scripts/tevox_period.py" --replay "$v/$arm" --output "$out/$arm"
        cmp "$v/$arm/summary.tsv" "$out/$arm/summary.tsv"
    done
done
python3 -B "$s/screen.py" "$v" "$out"
for t in screen support loci focus; do
    cmp "$v/$t.tsv" "$out/$t.tsv"
done
cat "$out/screen.tsv"
echo 'All alpha.20 evidence tables matched.'
