# Replay the distant comparison

The [study design](design.md) separates the original holdout, replication,
and exploratory real-data work. Commands run from the repository root.
Use a fresh destination for each run. Python 3.8+, a C compiler, gzip and
minimap2 are required. Results below used minimap2 2.30-r1287 on Linux.
Only the optional second bootstrap stream needs NumPy (tested with 2.3.5).

## Synthetic tests

```bash
set -euo pipefail
make -j2
study=studies/validation/distant
for split in dev blind replicate; do
    python3 -B "$study/run.py" --split "$split" --output "work/$split"
done
python3 -B "$study/stress.py" --output work/compat-stress.json
```

The driver generates [labelled sequences](challenge.md) and aligns the
assemblies from scratch. The graph never sees truth labels. Four score
reports compare `raw` (original v2), `strict` (stricter original paths),
`plus` (targeted supplement), and `combined` (both changes). The release
check additionally compared raw predictions byte for byte with 72875e6.
The compatibility stress test uses the pre-existing 4- and 6-tip tree
scenarios, independent of the alignment challenge.

## Public assemblies

Prepare inputs and original v2 graphs as documented in
[real_tree](../real_tree/README.md). This round uses the six fly assemblies
and primate panels chr2 and chr7. Set `work` to the original data root.
Follow [chain download and usage conditions](checks.md) for the optional
independent location check. Omit `--chains` to skip this check.
The graph and trees do not read the chains or reference tree as evidence.

```bash
study=studies/validation/distant
work="$PWD/work"
python3 -B "$study/run.py" --panel "$work/fly" --fly --chains "$work/chains" \
    --output "$work/distant-flies"
for k in 2 7; do
    python3 -B "$study/run.py" --panel "$work/panels/chr$k" --output "$work/distant-chr$k"
done
for variant in raw plus combined; do
    python3 -B "$study/jackknife.py" --matrix "$work/distant-flies/$variant/quartet.matrix.tsv" \
        --reference '(droAna2,((droYak2,droEre1),(dm6,(droSim1,droSec1))));' \
        --output "$work/jack-$variant"
done
```

The input panels must contain their original genomic alignments, manifests,
and `native/states.tsv.gz`. No FASTA or chain files are included here.
The driver reconstructs the graphs sequentially. Keep several GB of RAM
free for the fly graph. For a faster audit, use the accompanying validation
archive. Its `states.tsv.gz` files can be passed directly to `tevox-tree`
and the simulation scores can be recalculated with `score.py`.
The raw graph used to choose probes is fixed for both downstream variants.

Compare `*.score.json` (tree), `*.tree.json` (coverage and inference),
`*.splits.tsv` (edge support), `quartet.quartets.tsv` (raw votes), and
`delta.json` (matched calls). The comparison matches the actual annotated
member sets. Changed components are counted separately from comparisons of
individual states. Use `both_retained` to restrict the latter to loci passing
both default tree filters. A split missed due to a polytomy and a conflicting
split are reported separately. Outgroup attachment is for display. Scores
are unrooted. All leave-one-tip-out analyses use the same already filtered
matrix with one column omitted, including loci that become uninformative.

Use NumPy to check support with an independent stream of 2,000 site
resamples (seed 41). Resampling the frequencies of complete patterns with
multinomial draws is equivalent in distribution to resampling whole loci.

```bash
for variant in raw plus combined; do
    dir="$work/distant-flies/$variant"
    python3 -B "$study/sensitivity.py" --matrix "$dir/compatibility.matrix.tsv" \
        --output "$dir/sensitivity.json"
done
```
