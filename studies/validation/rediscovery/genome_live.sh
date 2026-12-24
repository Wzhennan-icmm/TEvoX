#!/usr/bin/env bash
# From the repo root, starting with the study assemblies and older study outputs.
set -euo pipefail
base=${1:?study inputs root}
d=${2:?new output directory}
s=studies/validation/rediscovery
g="$base/a9/genomes"
f="$base/fly"
mm=${MINIMAP2:-minimap2}
python3 -B scripts/tevox_discover.py \
    --carrier yakuba="$g/GCA_047112585.1_ASM4711258v1.fa" \
    --carrier erecta="$g/GCA_047116545.1_ASM4711654v1.fa" \
    --control dm6="$f/dm6.fa" --control droSec1="$f/droSec1.fa" --control droSim1="$f/droSim1.fa" \
    --paf "$base/a13/renew/ye.paf.gz" --output "$d"
r="$d/rescue"
python3 -B "$s/genome_rescue.py" make "$d" "$g" "$f" "$r"
for sample in dm6 droSec1 droSim1; do
    "$mm" -x asm20 -k13 -w7 -m35 -n3 -s40 -p0.4 -N20 -t1 -c --eqx \
        "$f/$sample.fa" "$r/probes.fa" | gzip -1 > "$r/$sample.paf.gz"
done
python3 -B "$s/genome_rescue.py" verify "$d" "$r" "$r"
python3 -B "$s/genome_rescue.py" extract "$g" "$r"
o="$d/overlap"
python3 -B "$s/genome_overlap.py" make "$f" "$base/a14/indels" "$base/a13/renew" "$base/a15" "$o"
for sample in yakuba erecta; do
    if [ "$sample" = yakuba ]; then acc=GCA_047112585; else acc=GCA_047116545; fi
    "$mm" -x asm5 -k17 -w9 -m50 -s60 -p0.5 -N20 -t1 -c --eqx \
        "$g/$acc"*.fa "$o/$sample.fa" | gzip -1 > "$o/$sample.paf.gz"
done
python3 -B "$s/genome_overlap.py" compare "$d" "$o" "$o"
python3 -B "$s/genome_unilateral.py" build "$d" "$base" "$d/one"
python3 -B "$s/genome_unilateral.py" score "$d" "$d/one" "$d/one"
python3 -B "$s/genome_unilateral.py" extract "$base" "$d/one"
python3 -B "$s/genome_overlap.py" compare "$d" "$o" "$d/one" one
