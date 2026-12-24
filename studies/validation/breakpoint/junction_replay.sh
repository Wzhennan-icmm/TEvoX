#!/usr/bin/env bash
set -euo pipefail
v=$1
out=$2
s=studies/validation/breakpoint
mkdir "$out"
python3 -B scripts/tevox_breakpoint.py --replay "$v/marina" --output "$out/marina"
diff -qr "$v/marina" "$out/marina"
python3 -B "$s/junction_sim.py" score "$v" "$out"
python3 -B "$s/junction_terminal.py" score "$v" "$out"
for f in terminal simulation; do cmp "$v/$f.tsv" "$out/$f.tsv"; done
