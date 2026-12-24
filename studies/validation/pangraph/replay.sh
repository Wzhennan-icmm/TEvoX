#!/usr/bin/env bash
# From the source directory: bash studies/validation/pangraph/replay.sh ../TEvoX-validation check21
set -euo pipefail
s=$(cd "$(dirname "$0")" && pwd)
r=$(cd "$s/../../.." && pwd)
in=$1
out=$2
mkdir "$out"
if [[ -f "$in/SHA256SUMS" ]]; then
    (cd "$in" && sha256sum -c --quiet SHA256SUMS)
fi
for stage in graph marina copies testsites cross outer; do
    bash "$s/${stage}_replay.sh" "$in/$stage" "$out/$stage"
done
mkdir "$out/core"
python3 -B "$s/core_check.py" replay "$in/core" "$out/core"
cmp "$in/core/summary.tsv" "$out/core/summary.tsv"
cmp "$in/core/review.tsv" "$out/core/review.tsv"
cmp <(gzip -dc "$in/core/seed_hosts.tsv.gz") <(gzip -dc "$out/core/seed_hosts.tsv.gz")
mkdir -p "$out/returns/sensitive"
for mode in '' /sensitive; do
    python3 -B "$s/return_score.py" "$in" "$in/returns$mode" "$out/returns$mode"
    cmp "$in/returns$mode/verification.tsv" "$out/returns$mode/verification.tsv"
done
python3 -B "$s/return_pair.py" "$in" "$in/returns" "$out/returns"
cmp "$in/returns/paired.tsv" "$out/returns/paired.tsv"
for p in full pilot blind; do
    orig="$in/nonauto/$p"
    dest="$out/nonauto/$p"
    if [[ $p == full ]]; then
        python3 -B "$r/scripts/tevox_nonauto.py" --replay "$orig" --output "$dest"
    else
        seed=210391
        if [[ $p == blind ]]; then seed=219445; fi
        python3 -B "$s/family_sim.py" "$dest" "$seed"
        cmp "$orig/metrics.tsv" "$dest/metrics.tsv"
        cmp <(gzip -dc "$orig/features.tsv.gz") <(gzip -dc "$dest/features.tsv.gz")
    fi
    for t in summary pooled families consensus; do cmp "$orig/$t.tsv" "$dest/$t.tsv"; done
done
python3 -B "$s/seed_score.py" score "$in/seeds" "$out/copies/seed_hosts.tsv.gz" "$out/seeds"
python3 -B "$s/nested.py" score "$in/seeds" "$out/seeds"
for t in groups stats stars nested_summary; do cmp "$in/seeds/$t.tsv" "$out/seeds/$t.tsv"; done
cmp <(gzip -dc "$in/seeds/audit.tsv.gz") <(gzip -dc "$out/seeds/audit.tsv.gz")
python3 -B "$s/joint.py" "$in/ledger.tsv" "$out"
for t in focus panels; do cmp "$in/$t.tsv" "$out/$t.tsv"; done
echo 'All graph, host, structural family and locus replay checks passed.'
