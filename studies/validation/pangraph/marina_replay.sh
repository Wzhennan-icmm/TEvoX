#!/usr/bin/env bash
set -euo pipefail
s=$(cd "$(dirname "$0")" && pwd)
r=$(cd "$s/../../.." && pwd)
v=$1
o=$2
mkdir "$o"
for p in reference holdout third; do
    python3 -B "$r/scripts/tevox_graph.py" --replay "$v/$p" --output "$o/$p"
    for t in anchors paths features network sample summary; do
        cmp "$v/$p/$t.tsv" "$o/$p/$t.tsv"
    done
    for a in divergent divergent_break spaced spaced_break; do
        python3 -B "$r/scripts/tevox_continuity.py" --replay "$v/$p/$a" --output "$o/$p/$a"
        cmp "$v/$p/$a/summary.tsv" "$o/$p/$a/summary.tsv"
    done
done
python3 -B "$s/marina_verify.py" replay "$v" "$o"
python3 -B "$s/marina_corridor.py" replay "$v" "$o"
python3 -B "$s/marina_score.py" replay "$v" "$o"
for t in assembly edges markers corridor transfers performance focal; do
    cmp "$v/$t.tsv" "$o/$t.tsv"
done
awk -F '\t' 'NR==1 || $2=="all"' "$o/performance.tsv"
