#!/usr/bin/env bash
set -euo pipefail
s=$(dirname "$0")
python3 -B "$s/graph_sim.py" --replay "$1" --output "$2"
python3 -B "$s/graph_audit.py" replay "$1/audit" "$2/audit"
cmp "$1/audit/checks.tsv" "$2/audit/checks.tsv"
python3 -B "$s/graph_audit.py" replay "$1/audit_holdout" "$2/audit_holdout"
cmp "$1/audit_holdout/checks.tsv" "$2/audit_holdout/checks.tsv"
python3 -B "$s/graph_audit.py" replay "$1/audit_third" "$2/audit_third"
cmp "$1/audit_third/checks.tsv" "$2/audit_third/checks.tsv"
python3 -B "$s/graph_symmetry.py" replay "$1/symmetry" "$2/symmetry"
cmp "$1/symmetry/agreement.tsv" "$2/symmetry/agreement.tsv"
