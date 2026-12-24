#!/usr/bin/env bash
# First argument is the old split search directory with outer.fa and outer.tsv.
set -euo pipefail
a=$1
d=$2
s=studies/validation/breakpoint
mkdir "$d" "$d/bundle"
python3 -B "$s/junction_live.py" "$a" "$d/input.tsv"
python3 -B scripts/tevox_breakpoint.py --windows "$d/input.tsv" --output "$d/bundle/marina"
python3 -B "$s/junction_terminal.py" measure "$d/input.tsv" "$d/bundle"
python3 -B "$s/junction_terminal.py" score "$d/bundle" "$d/bundle"
python3 -B "$s/junction_sim.py" measure "$d/bundle"
python3 -B "$s/junction_sim.py" score "$d/bundle" "$d/bundle"
