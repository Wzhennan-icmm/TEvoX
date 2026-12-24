#!/bin/bash
# $1 = root containing a9/genomes, a15/mosaic/raw3 and a19/copies.
# $2 = new measurement directory, including a sequence-free bundle.
set -euo pipefail
s=$(dirname "$0")
mkdir "$2"
python3 -B "$s/transcripts.py" live "$1" "$2"
python3 -B "$s/transcripts_rbh.py" live "$1" "$2/bundle"
python3 -B "$s/transcripts_controls.py" live "$1" "$2/bundle"
