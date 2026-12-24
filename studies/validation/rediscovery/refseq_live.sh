#!/bin/bash
# Input: rediscovery genome, focus, raw genomes with RefSeq GFF, fresh output.
set -euo pipefail
s=$(dirname "$0")
python3 -B "$s/refseq.py" align "$1" "$2" "$3" "$4"
python3 -B "$s/refseq.py" annotate "$3" "$4"
python3 -B "$s/refseq.py" score "$4" "$4"
python3 -B "$s/refseq_models.py" measure "$3" "$4"
python3 -B "$s/refseq_models.py" score "$4" "$4"
