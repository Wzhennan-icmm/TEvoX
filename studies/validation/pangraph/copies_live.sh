#!/usr/bin/env bash
# Base contains fly and a9, a13, a15, a16, a17, a19, a20. Supply a WGS
# shortlist FASTA as the optional third argument for host transfer.
set -euo pipefail
s=$(cd "$(dirname "$0")" && pwd)
b=$1
out=$2
mkdir "$out"
"${CXX:-c++}" -std=c++17 -O3 -Wall -Wextra "$s/copies_scan.cpp" -o "$out/scan"
for stage in prepare scan screen; do
    python3 -B "$s/copies_measure.py" "$stage" "$b" "$out"
done
python3 -B "$s/copies_reduce.py" live "$b" "$out"
if [[ $# -eq 3 ]]; then
    python3 -B "$s/copies_seeds.py" live "$b" "$3" "$out/scan" "$out/bundle"
fi
python3 -B "$s/copies_audit.py" report "$out/bundle" "$out/bundle"
python3 -B "$s/copies_audit.py" hashes "$b" "$out/bundle" "${@:3}"
