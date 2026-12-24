#!/usr/bin/env bash
# From the TEvoX source root. Extra assemblies are adjacent to the new work directory.
set -euo pipefail
s=studies/validation/reconstruction
v=$1
fly=$2
outer=$3
work=$4
minimap=$5
mkdir "$work"
c++ -O3 -std=c++17 -Wall -Werror "$s/empty_dp.cpp" -o "$work/dp"
python3 -B "$s/empty_map.py" "$v" "$fly" "$outer" "$work" "$minimap"
d="$work/bundle"
python3 -B "$s/empty_score.py" prior "$v" "$d"
python3 -B "$s/empty_live.py" "$v" "$fly" "$outer" "$work" "$minimap"
python3 -B "$s/empty_score.py" "$d" "$d"
python3 -B "$s/empty_sim.py" "$d" "$d" "$work/dp"
