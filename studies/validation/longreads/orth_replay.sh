#!/usr/bin/env bash
set -euo pipefail
s=$(cd "$(dirname "$0")" && pwd)
v=$1
o=$2
mkdir "$o"
python3 -B "$s/orth_project.py" "$v" "$o"
python3 -B "$s/orth_extra.py" score "$v" "$o"
python3 -B "$s/orth_score.py" "$v" "$o"
python3 -B "$s/orth_audit.py" score "$v" "$o"
python3 -B "$s/orth_bridge.py" transfer "$v" "$o"
python3 -B "$s/orth_bridge.py" score "$v" "$o"
for x in coordinates extra background verified events summary_coordinates summary_extra four_arms audit transfers bridge; do
    cmp "$v/$x.tsv" "$o/$x.tsv"
done
if [[ -s "$v/../family/review.tsv" ]]; then
    cp "$v/family_sites.tsv" "$o/family_sites.tsv"
    python3 -B "$s/orth_audit.py" snapshot "$v/../family" "$o"
    cmp "$v/family_check.tsv" "$o/family_check.tsv"
fi
echo 'Reciprocal placement, arm agreement, background and short-path audits matched.'
