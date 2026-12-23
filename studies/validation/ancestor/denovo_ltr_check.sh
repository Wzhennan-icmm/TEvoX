#!/usr/bin/env bash
set -euo pipefail
d=$1
fly=$2
db=$3
control=$4
v="$d/bundle"
python3 -B - "$fly" "$v" > "$d/ltr.fa" <<'PY'
from pathlib import Path
import csv,sys
sys.path.insert(0,'scripts')
from tevox_denovo import fasta,region
fly,v=map(Path,sys.argv[1:])
for g in ['droYak2','droEre1']:
    dna=fasta(fly/(g+'.fa'))
    with (v/'calibration.tsv').open() as f:
        for r in csv.DictReader(f,delimiter='\t'):
            if r['genome_id']==g:
                print('>A'+r['index'],region(dna,r['contig'],int(r['start']),int(r['end'])),sep='\n')
    del dna
PY
for m in library control;do
    if [ "$m" = library ]; then target=$db; else target=$control;fi
    blastn -task megablast -query "$d/ltr.fa" -db "$target" -dust yes -word_size 20 \
        -max_target_seqs 30 -evalue 1e-8 \
        -outfmt '6 qseqid sseqid qlen qstart qend sstart send bitscore evalue pident length slen' > "$v/$m.ltr.tsv"
done
