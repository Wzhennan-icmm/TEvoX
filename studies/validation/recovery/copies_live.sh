#!/usr/bin/env bash
set -euo pipefail
base=${1:?scratch root}
out=${2:?new output}
s=$(dirname "$0")
mkdir "$out"
python3 -B "$s/copies.py" live "$base" "$out"
mkdir "$out/bundle/long"
python3 -B "$s/copies_long.py" search "$base" "$out/bundle/long"
python3 -B "$s/copies_long.py" finish "$base" "$out"
b="$out/bundle/coding"
python3 -B "$s/copies_coding.py" measure "$base" "$b"
python3 -B "$s/copies_coding.py" score "$b" "$b"
python3 -B "$s/copies_prior.py" measure "$base" "$b"
python3 -B "$s/copies_prior.py" score "$b" "$b"
python3 -B "$s/copies_exon.py" measure "$base" "$b"
python3 -B "$s/copies_exon.py" score "$b" "$b"
