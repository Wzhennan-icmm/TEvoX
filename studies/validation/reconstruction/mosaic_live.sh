#!/usr/bin/env bash
# The first argument is the alpha.14 validation root. The last is a new working directory.
set -euo pipefail
s=studies/validation/reconstruction
out=$8
mkdir "$out"
python3 -B "$s/mosaic_inputs.py" "$1" "$2" "$3" "$4" "$5" "$6" "$out/raw"
python3 -B "$s/mosaic_sim.py" "$out/raw" "$out/simraw"
mkdir "$out/bundle"
for m in real sim;do
    r="$out/raw"
    controls=$7
    if [[ "$m" == sim ]];then r="$out/simraw"; controls="$r/controls.fa"; fi
    python3 -B scripts/tevox_mosaic.py --alleles "$r/alleles.tsv" --library "$r/library.fa" \
        --exclude-refs "$r/exclude.txt" --controls "$controls" --output "$out/$m"
    mkdir "$out/bundle/$m"
    cp "$out/$m/"*.tsv "$out/bundle/$m/"
done
cp "$out/raw/positions.tsv" "$out/raw/curated.tsv" "$out/raw/exclude.txt" "$out/simraw/truth.tsv" "$out/bundle/"
python3 -B "$s/mosaic_report.py" "$out/bundle" "$out/bundle"
# The optional ninth argument points to the historical bodies directory.
if [[ $# == 9 ]];then
    c++ -O3 -std=c++17 "$s/mosaic_short.cpp" -o "$out/scan"
    python3 -B "$s/mosaic_short.py" scan "$out/raw/alleles.tsv" "$out/real/consensus.fa" \
        "$9" "$out/scan" "$out/bundle"
    python3 -B "$s/mosaic_short.py" score "$out/bundle" "$out/bundle"
fi
