#!/usr/bin/env bash
set -euo pipefail
d=$1
fly=$2
refs=$3
python3 -B - "$d" "$refs" <<'PY'
import sys
from pathlib import Path
sys.path.insert(0,'scripts')
from tevox_locate import extract_queries
root,refs=map(Path,sys.argv[1:])
keys=[r.split('\t')[0] for r in (root/'groups.tsv').read_text().splitlines()[1:]]
extract_queries([root/'bridges.tsv'],{g:refs/(g+'.fa.gz') for g in keys},
                1200,root/'bridge.fa',root/'extraction.tsv')
PY
map_target() {
    minimap2 -x asm20 -k11 -w5 -m35 -n3 -s40 -p0.5 -N5 -c --eqx -t1 \
        "$2" "$d/bridge.fa" 2>"$d/$1.log" | gzip -1n > "$d/$1.paf.gz"
}
map_target droAna2 "$fly/droAna2.fa"
map_target elegans "$refs/elegans.fa.gz"
