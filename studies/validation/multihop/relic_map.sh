#!/usr/bin/env bash
# Recompute the seven raw BLASTN screens after preparing the upstream FASTAs.
set -euo pipefail
a10=$1    # alpha.10 detector, run containing excluded.txt and pair definitions
library=$2 # alpha.9 library/results
extra=$3  # alpha.12 follow-up made by relic_extra.py
split=$4  # directory made by relic_generate.py
out=$5
mkdir "$out"
python3 -B - "$a10" "$library" "$out" <<'PY'
from pathlib import Path
import csv,sys
sys.path.insert(0,'scripts')
from tevox_orthology import sequences
prior,library,folder=map(Path,sys.argv[1:])
seq=sequences(library/'queries.fa')
for p in ['old','replicas']:
    with (prior/(p+'-pairs.tsv')).open() as f,(folder/(p+'.fa')).open('xb') as out:
        for r in csv.DictReader(f,delimiter='\t'):
            for key in ['left_id','right_id']:
                out.write(b'>'+r[key].encode()+b'\n'+seq[r[key]]+b'\n')
PY
for p in positive old replicas discordant shuffle split extra;do
    pairs="$a10/$p-pairs.tsv"
    case $p in
        split) fa="$split/split.fa"; pairs="$split/split-pairs.tsv" ;;
        extra) fa="$extra/extra.fa"; pairs="$extra/extra-pairs.tsv" ;;
        old|replicas) fa="$out/$p.fa" ;;
        *) fa="$a10/$p.fa" ;;
    esac
    blastn -task blastn -query "$fa" -db "$library/db" -word_size 7 -dust yes \
        -reward 1 -penalty -1 -gapopen 3 -gapextend 2 -evalue 10 -max_target_seqs 10000 \
        -outfmt '6 qseqid sseqid qlen qstart qend sstart send bitscore evalue pident length qseq sseq' > "$out/$p.raw"
    python3 -B scripts/tevox_relic.py --pairs "$pairs" --blast "$out/$p.raw" \
        --exclude-refs "$a10/excluded.txt" --output "$out/$p"
    echo "$p $(sha256sum "$fa" | cut -d' ' -f1) $(sha256sum "$out/$p.raw" | cut -d' ' -f1)" >> "$out/hashes.txt"
done
