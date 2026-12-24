#!/usr/bin/env bash
# Run from the source root. Input is read-only, output must be new.
set -euo pipefail
src=${1:?validation folder}
out=${2:?new output folder}
s=studies/validation/breakpoint
mkdir "$out"
for item in junction relative period;do
    bash "$s/${item}_replay.sh" "$src/$item" "$out/$item"
done
python3 -B "$s/adjacent.py" --junction "$out/junction/marina" --replay "$src/adjacent" --output "$out/adjacent"
diff -qr "$src/adjacent" "$out/adjacent"
mkdir "$out/host" "$out/dispersal" "$out/interruptions"
for panel in near far long join broken duplicate markers interrupted;do
    python3 -B scripts/tevox_host.py --replay "$src/host/$panel" --output "$out/host/$panel"
    diff -qr "$src/host/$panel" "$out/host/$panel"
done
python3 -B "$s/distal_score.py" "$src/host" "$out/host"
for f in diagnostics performance mapped;do
    cmp "$src/host/$f.tsv" "$out/host/$f.tsv"
done
python3 -B "$s/dispersal.py" score "$src/dispersal" "$out/dispersal"
for f in assembly enrichment;do
    cmp "$src/dispersal/$f.tsv" "$out/dispersal/$f.tsv"
done
for f in interruptions winner;do
    python3 -B "$s/$f.py" score "$src/interruptions" "$out/interruptions"
done
for f in interruptions paired selection;do
    cmp "$src/interruptions/$f.tsv" "$out/interruptions/$f.tsv"
done
echo 'All seven breakpoint study sections reproduced.'
