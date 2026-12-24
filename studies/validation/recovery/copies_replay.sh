#!/usr/bin/env bash
set -euo pipefail
in=${1:?feature folder}
out=${2:?new output folder}
s=$(dirname "$0")
mkdir "$out" "$out/long" "$out/coding"
python3 -B "$s/copies_long.py" replay "$in/long" "$out/long"
cmp <(gzip -cd "$in/long/locations.tsv.gz") <(gzip -cd "$out/long/locations.tsv.gz")
for mode in . long;do
    python3 -B "$s/copies.py" score "$in/$mode" "$out/$mode"
    cmp <(gzip -cd "$in/$mode/blocks.tsv.gz") <(gzip -cd "$out/$mode/blocks.tsv.gz")
    cmp "$in/$mode/independence.tsv" "$out/$mode/independence.tsv"
done
python3 -B "$s/copies_coding.py" score "$in/coding" "$out/coding"
python3 -B "$s/copies_prior.py" score "$in/coding" "$out/coding"
python3 -B "$s/copies_exon.py" score "$in/coding" "$out/coding"
for name in lift coding reference_summary exon_support;do
    cmp "$in/coding/$name.tsv" "$out/coding/$name.tsv"
done
