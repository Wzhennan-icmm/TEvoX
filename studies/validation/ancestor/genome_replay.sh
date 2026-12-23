#!/usr/bin/env bash
# Compare archived whole-genome evidence without access to the genome FASTAs.
set -euo pipefail
s=studies/validation/ancestor
data=$1
work=$2
mkdir "$work"
python3 -B "$s/genome.py" score "$data" "$work/fit"
python3 -B "$s/genome_context.py" score "$data" "$work/context"
diff -qr "$data/fit" "$work/fit"
diff -qr "$data/context" "$work/context"
echo "Whole-genome projection and regional checks reproduced"
