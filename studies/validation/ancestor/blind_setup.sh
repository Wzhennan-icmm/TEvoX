#!/usr/bin/env bash
# Run from the repository root to regenerate the E assemblies and the baseline.
set -euo pipefail
s=studies/validation/ancestor
out=$1
python3 -B "$s/blind_e.py" "$out"
for g in U V Z; do
    for k in 15 11; do
        w=9
        if [[ $k == 11 ]]; then w=5; fi
        minimap2 -x asm20 -k"$k" -w"$w" -m35 -n3 -s40 -p0.5 -N5 -c --eqx -t1 \
            "$out/fasta/$g.fa" "$out/original.fa" 2>"$out/$g.k$k.log" | gzip -1n >"$out/$g.k$k.paf.gz"
    done
done
bash studies/validation/multihop/blind_predict.sh "$out" "$out"
