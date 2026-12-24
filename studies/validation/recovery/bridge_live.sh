#!/usr/bin/env bash
set -euo pipefail
b=${1:?scratch root}
out=${2:?new directory}
s=$(dirname "$0")
mkdir "$out"
python3 -B - "$b" "$out" "$s" <<'PY'
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
sys.path.insert(0,sys.argv[3])
from bridge_measure import expand,hits,genome
from bridge_inner import measure
from bridge_return import prep
from bridge_remote import live
from bridge import derive,returns,screen,alternate
base,out = map(Path,sys.argv[1:3])
with TemporaryDirectory() as tmp:
    root = Path(tmp)
    expand(base,root,out)
    hits(root,out)
    derive(out,out)
    genome(base,root,out)
    measure(base,out)
    prep(base,root,out)
    live(base,out)
    returns(out,out)
    screen(out,out)
    alternate(out,out)
PY
