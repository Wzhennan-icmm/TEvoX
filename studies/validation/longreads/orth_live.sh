#!/usr/bin/env bash
# b contains previous a21, common references, and a22/family/bundle.
set -euo pipefail
s=$(cd "$(dirname "$0")" && pwd)
b=$1
out=$2
mkdir "$out"
d=$out/bundle
python3 -B "$s/orth_map.py" "$b" "$d"
python3 -B "$s/orth_project.py" "$d" "$d"
python3 -B "$s/orth_extra.py" live "$b" "$d"
python3 -B "$s/orth_extra.py" score "$d" "$d"
python3 -B "$s/orth_reverse.py" "$b" "$d"
python3 -B "$s/orth_score.py" "$d" "$d"
python3 -B "$s/orth_audit.py" snapshot "$b/a22/family/bundle" "$d"
python3 -B "$s/orth_audit.py" score "$d" "$d"
python3 -B "$s/orth_bridge.py" forward "$b" "$d"
python3 -B "$s/orth_bridge.py" backward "$b" "$d"
python3 -B "$s/orth_bridge.py" score "$d" "$d"
