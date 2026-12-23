#!/usr/bin/env bash
# Follow all loci with a shared library hit and two adjacent + two distal flanks.
set -euo pipefail
d=$1
fly=$2
genomes=$3
out=$4
mkdir "$out"
python3 -B - "$d" "$out" <<'PY'
from pathlib import Path
import csv,sys
d,out = map(Path,sys.argv[1:])
with (d/'anchor.tsv').open() as f:
    chosen={r['locus_id'] for r in csv.DictReader(f,delimiter='\t')
            if r['screen'] in ('ONE_LABEL','TWO_LABELS') and r['status']=='BOTH_SIDES'}
for g in ['droYak2','droEre1']:
    with (d/'family/loci.tsv').open() as f, (out/(g+'.bed')).open('x') as bed:
        for r in csv.DictReader(f,delimiter='\t'):
            if r['locus_id'] in chosen:
                print(*(r[g+'_'+k] for k in ('contig','start','end')),r['locus_id'],sep='\t',file=bed)
PY
for fa in "$genomes"/GC*.fa; do
    id=$(basename "$fa" .fa)
    case $id in
        GCA_047112585.*|GCF_016746365.*) g=droYak2 ;;
        GCA_047116545.*|GCF_003286155.*) g=droEre1 ;;
        *) continue ;;
    esac
    python3 -B scripts/tevox_remap.py --threads 1 --bed "$out/$g.bed" --source "$fly/$g.fa" \
        --target "$fa" --output "$out/${id%%.*}"
done
