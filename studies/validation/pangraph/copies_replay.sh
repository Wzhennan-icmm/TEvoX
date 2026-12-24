#!/usr/bin/env bash
set -euo pipefail
s=$(cd "$(dirname "$0")" && pwd)
src=$1
out=$2
mkdir "$out"
python3 -B "$s/copies_reduce.py" score "$src" "$out"
cmp "$src/summary.tsv" "$out/summary.tsv"
gzip -t "$src/blocks.tsv.gz" "$out/blocks.tsv.gz"
cmp <(gzip -dc "$src/blocks.tsv.gz") <(gzip -dc "$out/blocks.tsv.gz")
if [[ -f "$src/seed_evidence.tsv.gz" || -f "$src/seed_hosts.tsv.gz" ]]; then
    python3 -B "$s/copies_seeds.py" score "$src" "$out"
    gzip -t "$src/seed_hosts.tsv.gz" "$out/seed_hosts.tsv.gz"
    cmp <(gzip -dc "$src/seed_hosts.tsv.gz") <(gzip -dc "$out/seed_hosts.tsv.gz")
fi
python3 -B "$s/copies_audit.py" report "$src" "$out"
cmp "$src/audit.tsv" "$out/audit.tsv"
echo 'Copy component and host evidence tables matched.'
