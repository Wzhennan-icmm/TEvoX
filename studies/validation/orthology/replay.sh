#!/usr/bin/env bash
# Run from the repository root with a prepared six-assembly panel and six dm3 chains.
set -euo pipefail
if [[ $# != 3 ]]; then
    echo "usage: bash $0 FLY_PANEL CHAIN_DIR NEW_OUTPUT_DIR" >&2
    exit 2
fi
fly=$1
chains=$2
work=$3
study=studies/validation/orthology
bin=${TEVOX_BIN:-./tevox}
jobs=${JOBS:-1}
mkdir "$work"
python3 -B - "$chains" "$work/chains.tsv" <<'PY'
import sys
from pathlib import Path
sys.path.insert(0, 'studies/validation/distant')
from check_chains import verify
checked = verify(Path(sys.argv[1]))
with open(sys.argv[2], 'x') as f:
    print('genome_id', 'path', sep='\t', file=f)
    for sample, path in checked.items():
        print(sample, path.resolve(), sep='\t', file=f)
PY
python3 -B "$study/fly_fragments.py" "$fly" "$work/metadata.tsv"
python3 -B scripts/tevox_fragments.py --manifest "$fly/genomes.tsv" \
    --metadata "$work/metadata.tsv" --output "$work/merged"

# Rebuild the original graph and the TE-targeted supplement for each BED.
for panel in raw merged; do
    if [[ $panel == raw ]]; then
        manifest="$fly/genomes.tsv"
        control=previous
    else
        manifest="$work/merged/genomes.tsv"
        control=fragment
    fi
    base="$work/$control"
    mkdir "$base"
    "$bin" graph --manifest "$manifest" --alignments "$fly/alignments.tsv" \
        --gzip-output --output "$base/raw"
    python3 -B scripts/tevox_distant.py --manifest "$manifest" \
        --alignments "$fly/alignments.tsv" --states "$base/raw.states.tsv.gz" \
        --scope polymorphic --threads "$jobs" --output "$base/probes"
    for mode in strict plus; do
        flags=()
        if [[ $mode == strict ]]; then flags+=(--strict-junctions); fi
        native="$work/$control-$mode"
        mkdir "$native"
        "$bin" graph --manifest "$manifest" --alignments "$base/probes/alignments.tsv" \
            "${flags[@]}" --gzip-output --output "$native/graph"
        python3 -B scripts/tevox_orthology.py --manifest "$manifest" \
            --chains "$work/chains.tsv" --states "$native/graph.states.tsv.gz" \
            --jobs "$jobs" --output "$work/$panel-$mode"
        for stage in "$control" "$panel"; do
            dest="$work/compare/$stage-$mode"
            mkdir -p "$dest"
            changes=()
            if [[ $stage == "$control" ]]; then
                states="$native/graph.states.tsv.gz"
            else
                states="$work/$stage-$mode/states.tsv.gz"
                if [[ $stage == merged ]]; then
                    changes+=(--changes "$work/$stage-$mode/changes.tsv")
                fi
            fi
            for method in compatibility insertion; do
                python3 -B scripts/tevox_tree.py --states "$states" --method "$method" \
                    --outgroup droAna2 --seed 17 --bootstrap 200 --output "$dest/$method"
            done
            OPENBLAS_NUM_THREADS=1 python3 -B "$study/resample.py" \
                --matrix "$dest/insertion.matrix.tsv" "${changes[@]}" --output "$dest/replicate.json"
            if [[ $stage == merged ]]; then
                python3 -B "$study/linkage.py" --matrix "$dest/insertion.matrix.tsv" \
                    --states "$states" --manifest "$manifest" --output "$work/linkage-$mode.json"
            fi
        done
    done
done
# Only the independent scorer below receives the published topology.
ref='(droAna2,((droYak2,droEre1),(dm6,(droSim1,droSec1))));'
for dest in "$work"/compare/*; do
    for method in compatibility insertion; do
        python3 -B studies/validation/real_tree/score.py --tree "$dest/$method.tree.nwk" \
            --reference "$ref" --output "$dest/$method.score.json"
    done
done
python3 -B "$study/summary.py" "$work/compare" > "$work/results.tsv"
