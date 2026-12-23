#!/usr/bin/env bash
set -euo pipefail
v=$1
w=$2
s=studies/validation/multihop
mkdir "$w"
(cd "$v" && sha256sum -c SHA256SUMS >/dev/null)
mkdir "$w/fly"
for m in chain shallow; do
    bash "$s/project.sh" "$v" "$w/fly" "$m"
    while IFS= read -r -d '' f; do
        cmp "$f" "$v/${f#"$w/fly/"}"
    done < <(find "$w/fly/$m" -name '*.tsv' -print0)
done
python3 -B scripts/tevox_relay.py --run "$w/fly/chain" --groups "$v/inputs/groups.tsv" --output "$w/relay"
diff -qr "$v/relay" "$w/relay"
cp -R "$v/inputs" "$w/fly/"
python3 -B "$s/fit.py" "$w/fly" "$w/trees"
diff -qr "$v/trees" "$w/trees"
bash "$s/blind_replay.sh" "$v/blind" "$w/blind"
bash "$s/blind_relay_replay.sh" "$w/blind" "$v/supplement" "$w/supplement"
bash "$s/copy_replay.sh" "$v/copy" "$w/copy"
bash "$s/relic_replay.sh" "$v/relic" "$w/relic"
bash "$s/renew_replay.sh" "$v/renew" "$w/renew"
echo "Multi-stage fly study reproduced"
