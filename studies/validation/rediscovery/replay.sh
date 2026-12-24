#!/usr/bin/env bash
# Run from the repository root with the extracted validation folder and a new output folder.
set -euo pipefail
v=${1:?input archive}
o=${2:?new output}
s=studies/validation/rediscovery
mkdir "$o"
bash "$s/family_replay.sh" "$v/family" "$o/family"
bash "$s/profile_replay.sh" "$v/profile" "$o/profile" "$o/family/real/members.tsv"
python3 -B scripts/tevox_origin.py --panel "$v/panel.tsv" --groups "$v/groups.tsv" \
   --ultrashort "$o/profile/real" --output "$o/origin"
diff -qr "$v/origin" "$o/origin"
bash "$s/genome_replay.sh" "$v/genome" "$o/genome"
bash "$s/refseq_replay.sh" "$v/refseq" "$o/refseq"
bash "$s/split_replay.sh" "$v/split" "$o/split_result"
diff -qr "$v/split_result" "$o/split_result"
python3 -B "$s/focus.py" score "$v/focus" "$o/focus"
python3 -B "$s/focus_relatives.py" score "$v/focus" "$o/focus"
for name in transfer relatives;do cmp "$v/focus/$name.tsv" "$o/focus/$name.tsv"; done
for panel in deep deep_all; do
    python3 -B scripts/tevox_ultrashort.py --replay "$v/$panel" --output "$o/$panel"
    cmp "$v/$panel/summary.tsv" "$o/$panel/summary.tsv"
done
python3 -B "$s/cycle.py" score "$v" "$o"
cmp "$v/blocks.tsv" "$o/blocks.tsv"
python3 -B "$s/candidate.py" "$v" "$o/search"
diff -qr "$v/search" "$o/search"
python3 -B "$s/polarity.py" "$v" "$o/joins"
for name in totals geometry;do cmp "$v/joins/$name.tsv" "$o/joins/$name.tsv"; done
cmp <(gzip -cd "$v/joins/states.tsv.gz") <(gzip -cd "$o/joins/states.tsv.gz")
for test in short_edit hexamer; do python3 -B "$s/$test.py" score "$v" "$o"; done
for name in short hexamer_result; do cmp "$v/$name.tsv" "$o/$name.tsv"; done
python3 -B "$s/ledger.py" "$v" "$o"
for name in decisions ledger;do cmp "$v/$name.tsv" "$o/$name.tsv"; done
python3 -B scripts/tevox_mosaic.py --replay "$v/followup" --output "$o/followup"
diff -qr "$v/followup" "$o/followup"
echo "All rediscovery decisions verified."
