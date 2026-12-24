#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=${1:?usage: prospect_live.sh scratch fresh_bundle}
out=${2:?missing fresh_bundle}
mkdir -p "$out"
python3 -B "$here/prospect_map.py" "$root" "$out"
python3 -B "$here/prospect_repeat.py" "$root" "$out"
python3 -B "$here/prospect_holdout.py" "$root" "$out"
python3 -B "$here/prospect_score.py" "$out" "$out"
