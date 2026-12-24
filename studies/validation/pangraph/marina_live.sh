#!/usr/bin/env bash
set -euo pipefail
s=$(cd "$(dirname "$0")" && pwd)
r=$(cd "$s/../../.." && pwd)
b=$1
o=$2
mkdir "$o"
mkdir "$o/bundle"
python3 -B "$s/marina_live.py" "$b" "$o/panel"
python3 -B "$s/marina_hold.py" "$b" "$o/h2"
python3 -B "$r/scripts/tevox_graph.py" --first-tie --windows "$o/panel/windows.tsv" --anchors "$o/panel/anchors.tsv" --output "$o/live"
python3 -B "$r/scripts/tevox_graph.py" --first-tie --windows "$o/h2/windows.tsv" --anchors "$o/h2/anchors.tsv" --output "$o/holdrun"
python3 -B "$s/marina_hold.py" "$b" "$o/h3" "$o/h2"
python3 -B "$r/scripts/tevox_graph.py" --first-tie --windows "$o/h3/windows.tsv" --anchors "$o/h3/anchors.tsv" --output "$o/thirdrun"
python3 -B "$s/marina_verify.py" measure "$b" "$o/bundle"
python3 -B "$s/marina_corridor.py" measure "$b" "$o/bundle"
python3 -B "$s/marina_score.py" archive "$b" "$o"
