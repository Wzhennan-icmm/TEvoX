#!/usr/bin/env bash
set -euo pipefail
if [ "$#" -ne 2 ]; then
    echo "Usage: bash $0 BUNDLE NEWOUT" >&2
    exit 2
fi
here="$(cd "$(dirname "$0")" && pwd)"
python3 -B "$here/ancestral_blind.py" --replay "$1" --output "$2"
cat "$2/metrics.tsv"
