#!/usr/bin/env bash
# Apply the new independent host tile check to every extra REVIEW record.
set -euo pipefail
panel=$1
loci=$2
fly=$3
genomes=$4
out=$5
mkdir "$out"
python3 -B - "$panel" "$loci" "$out" <<'PY'
from pathlib import Path
import csv,sys
panel,loci,out=map(Path,sys.argv[1:])
with panel.open() as f:
    chosen={r['locus_id'] for r in csv.DictReader(f,delimiter='\t') if r['status']=='REVIEW'}
with loci.open() as f:
    rows=[r for r in csv.DictReader(f,delimiter='\t') if r['locus_id'] in chosen]
if len(rows)!=len(chosen) or any(r['status']!='NO_SHARED_REFERENCE' for r in rows):
    raise ValueError('missing or unexpected alpha.12 intervals')
for g in ['droYak2','droEre1']:
    with (out/(g+'.bed')).open('x') as bed:
        for r in rows:
            print(*(r[g+'_'+k] for k in ('contig','start','end')),r['locus_id'],sep='\t',file=bed)
PY
for fa in "$genomes"/GC*.fa; do
    id=$(basename "$fa" .fa)
    case $id in
        GCA_047112585.*|GCF_016746365.*) g=droYak2 ;;
        GCA_047116545.*|GCF_003286155.*) g=droEre1 ;;
        *) continue ;;
    esac
    python3 -B scripts/tevox_copy.py --threads 1 --bed "$out/$g.bed" --source "$fly/$g.fa" \
        --target "$fa" --output "$out/${id%%.*}"
done
