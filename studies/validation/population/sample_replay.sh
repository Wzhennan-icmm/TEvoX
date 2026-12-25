#!/usr/bin/env bash
set -euo pipefail
s=$(cd "$(dirname "$0")" && pwd)
mkdir "$2"
python3 -B "$s/sample_audit.py" audit "$1" "$2"
for file in support sections samples omit; do
    cmp "$1/$file.tsv" "$2/$file.tsv"
done
echo 'Source metadata, hole numbering and focal spot counts matched.'
