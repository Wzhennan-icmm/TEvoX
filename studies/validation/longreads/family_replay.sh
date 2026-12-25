#!/usr/bin/env bash
set -euo pipefail
s=$(cd "$(dirname "$0")" && pwd)
src=$1
out=$2
mkdir "$out"
for stage in group review sensitivity fragment_score; do
    python3 -B "$s/family_$stage.py" "$src" "$out"
done
for file in candidates screen review background links columns holdout cross_profile conditional fragment_review; do
    cmp "$src/$file.tsv" "$out/$file.tsv"
done
cmp <(gzip -dc "$src/seed_hosts.tsv.gz") <(gzip -dc "$out/seed_hosts.tsv.gz")
echo 'Comparative family, host and partial-fragment diagnostics agree.'
