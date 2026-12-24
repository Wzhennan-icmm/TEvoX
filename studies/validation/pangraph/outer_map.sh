#!/usr/bin/env bash
set -euo pipefail
base=$1
dir=$2
python3 -B - "$dir/paoref.fa" "$dir/queries.fa" <<'PY'
from pathlib import Path
import sys
p=Path(sys.argv[1]).read_text().splitlines()
assert p[0]=='>Dyak.droYak2.TE_00000499_INT#LTR/Pao'
s=''.join(p[1:])
assert len(s)==7400 and s[674:676]==s[888:890]
Path(sys.argv[2]).write_text('>full\n'+s+'\n>short\n'+s[:676]+s[890:]+'\n')
PY
minimap2 -x asm20 -t 2 -k 13 -w 7 -m 80 -s 80 -c --eqx -N 2000 -p 0.05 \
  "$base"/a9/genomes/GCF_016746365.2*.fa "$dir/queries.fa" \
  | awk -F '\t' 'BEGIN{OFS="\t"}{for(i=13;i<=NF;i++)if(substr($i,1,5)=="cg:Z:")print $1,$2,$3,$4,$5,$6,$7,$8,$9,$10,$11,$12,substr($i,6)}' \
  | gzip -n > "$dir/bundle/pao.paf.gz"
