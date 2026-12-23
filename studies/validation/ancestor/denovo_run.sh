#!/usr/bin/env bash
# Run with BLAST+ in PATH after the annotation-free probe panels are ready.
set -euo pipefail
d=$1
fly=$2
indel=$3
extended=$4
mask=$5
controls=$6
assemblies=$7
outer=$8
db=$9
s=studies/validation/ancestor
mkdir "$d"
mkdir "$d/bundle"
c++ -O3 -std=c++17 "$s/denovo_scan.cpp" -o "$d/scan"
"$d/scan" "$fly/droYak2.fa" "$fly/droYak2_droEre1.paf" > "$d/islands.tsv"
for g in droYak2 droEre1; do "$d/scan" "$fly/$g.fa" --all > "$d/$g.tsv"; done
python3 -B "$s/denovo_old.py" "$fly" "$d/old"
python3 -B "$s/denovo_sim.py" "$d/simulation"
python3 -B "$s/denovo_islands.py" "$fly" "$d/islands.tsv" "$mask" "$d/islands"
python3 -B "$s/denovo_overlap.py" "$d/islands.tsv" "$indel/all" "$indel" "$d/bundle/overlap.tsv" "$d/single"
python3 -B "$s/denovo_extra.py" "$fly" "$d" "$mask" "$d/extra"
python3 -B "$s/denovo_network.py" "$fly" "$d" "$mask" "$d/network"
mkdir "$d/long"
cp "$extended/all/"{positions.tsv,pairs.tsv,bodies.fa} "$d/long/"
for v in old gaps long single islands extra network simulation; do
    p="$d/$v"; g=$fly; bed=$mask
    if [ "$v" = gaps ]; then p=$indel; fi
    if [ "$v" = simulation ]; then g="$p"; bed="$p/mask.tsv"; fi
    bash "$s/denovo_map.sh" "$p/bodies.fa" "$g" "$d/$v-raw"
    bash "$s/denovo_controls.sh" "$p/bodies.fa" "$controls" "$d/$v-raw/control.gz"
    python3 -B scripts/tevox_denovo.py --assembly droYak2="$g/droYak2.fa" --assembly droEre1="$g/droEre1.fa" \
        --hits droYak2="$d/$v-raw/droYak2.gz" --hits droEre1="$d/$v-raw/droEre1.gz" \
        --mask "$bed" --controls "$d/$v-raw/control.gz" --pairs "$p/pairs.tsv" --positions "$p/positions.tsv" \
        --consensus --output "$d/$v-out"
done
bash "$s/denovo_sensitive.sh" "$d" "$fly" "$indel"
python3 -B "$s/denovo_archive.py" "$d" "$indel"
python3 -B "$s/denovo_score.py" "$d/bundle" "$d/bundle"
python3 -B "$s/denovo_follow.py" "$d/bundle" "$d/bundle" "$fly" "$outer"
bash "$s/denovo_rna.sh" "$d" "$fly" "$assemblies" "$db" "$controls" "$indel"
c++ -O3 -std=c++17 "$s/denovo_ltr.cpp" -o "$d/ltr"
for g in droYak2 droEre1; do "$d/ltr" < "$fly/$g.fa" > "$d/bundle/$g.ltr.tsv"; done
python3 -B "$s/denovo_ltr.py" "$d/bundle" "$d/bundle" "$fly" "$mask"
bash "$s/denovo_ltr_check.sh" "$d" "$fly" "$db" "$controls"
cp "${10}" "$d/bundle/excluded.txt"
python3 -B "$s/denovo_veto.py" "$d/bundle" "$d/bundle"
