#!/usr/bin/env bash
# Usage: copies_live.sh alpha15-validation fly refseq excluded.fa library.fa output
set -euo pipefail
v=$1
fly=$2
ref=$3
excluded=$4
library=$5
out=$6
s=$(dirname "$0")
mkdir "$out"
${CXX:-c++} -std=c++17 -O3 "$s/copies_scan.cpp" -o "$out/scan"
${CXX:-c++} -std=c++17 -O3 "$s/copies_edit.cpp" -o "$out/edit"
python3 -B "$s/copies.py" prepare "$v" "$fly" "$ref" "$out"
python3 -B "$s/copies_focus.py" prepare "$out"
stream() {
    if [[ $1 = *.gz ]]; then gzip -cd "$1"; else cat "$1"; fi
}
for g in droYak2 droEre1 yakGCF ereGCF exclude library; do
    case "$g" in
        dro*) file=$fly/$g.fa ;;
        yak*) file=$ref/GCF_016746365.2_Prin_Dyak_Tai18E2_2.1.fa ;;
        ere*) file=$ref/GCF_003286155.1_DereRS2.fa ;;
        exclude) file=$excluded ;;
        library) file=$library ;;
    esac
    if [[ $g = *GCF && ! -f $file ]]; then file=${file%.fa}.fna.gz; fi
    stream "$file" | "$out/scan" "$out/queries.tsv" | gzip -1 > "$out/$g.tsv.gz"
    stream "$file" | "$out/edit" "$out/focus.tsv" | gzip -1 > "$out/$g.edit.gz"
done
python3 -B "$s/copies.py" extract "$v" "$fly" "$ref" "$out"
python3 -B "$s/copies_focus.py" extract "$fly" "$ref" "$excluded" "$library" "$out"
python3 -B "$s/copies.py" score "$out" "$out"
python3 -B "$s/copies_focus.py" score "$out" "$out"
