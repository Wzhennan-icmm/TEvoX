# Six Drosophila genomes and a separate simulated holdout

See the [Chinese results](../../../docs/ORTHOLOGY.zh-CN.md),
[protocol](design.md), [reference tree](../real_tree/reference.md) and
[16 paired results](results.tsv). The same six species were used for
development and evaluation. Neither the reference topology nor the direct
outgroup audits were used to assign TE states. This is an exploratory
comparison with a previously known tree. The synthetic mapping holdout is
separate. Keep fresh outputs for every run.

## Replay without public data

From the checkout, with Python 3.8+ (simulation checksums were frozen
under CPython 3.12.14), run the following commands. The full test suite
also requires a C compiler, make, bash and gzip.

```bash
set -euo pipefail
make -j2 check
s=studies/validation/orthology
mkdir -p work
for k in dev holdout; do
    python3 -B "$s/simulate.py" --split "$k" --output "work/in-$k"
    python3 -B scripts/tevox_orthology.py --manifest "work/in-$k/genomes.tsv" \
        --chains "work/in-$k/chains.tsv" --output "work/out-$k"
    python3 -B studies/validation/distant/score.py --truth "work/in-$k/truth.tsv" \
        --states "work/out-$k/states.tsv.gz" --output "work/out-$k/score.json"
done
python3 -B "$s/stress.py" --output work/stress.json
```

The [mapping simulation](simulation.md) supplies known local blocks. The
separate tree stress test replays the 112 archived matrices, checks
their hashes and four prior methods, then fits the insertion model.

The companion validation archive has all eight state tables, matrices,
independent checks and support reports. Use the following commands with
the extracted validation directory. The first command compares all paired
matrix and tree hashes and checks independent fits. The second reconstructs
the main tree from the compact state table.

```bash
bundle=TEvoX-validation
python3 -B studies/validation/orthology/summary.py "$bundle/compare" | diff - studies/validation/orthology/results.tsv
python3 -B scripts/tevox_tree.py --states "$bundle/merged-strict/states.tsv.gz" \
    --method insertion --outgroup droAna2 --bootstrap 200 --seed 17 --output work/rerun
cmp work/rerun.splits.tsv "$bundle/compare/merged-strict/insertion.splits.tsv"
```

## Full public-data replay

Use Linux with room for the assemblies, original and targeted alignments
and intermediate graph files. This study used 16 GiB RAM, minimap2
2.30-r1287 and NumPy 2.3.5. Only research checks that use resample.py
need NumPy. The shipped inference commands use the standard library.
Keep the six [exact assembly/annotation releases](../real_tree/fly_inputs.md),
the full raw/ directory, and the original 15 primary EQX PAFs.
See [alignment details](../real_tree/README.md) and the [UCSC chain
download terms and hashes](../distant/checks.md). Reusing the verified
public panel avoids regenerating whole-genome alignments.

```bash
set -euo pipefail
make -j2
mkdir -p work/chains
python3 -B studies/validation/real_tree/fly_inputs.py work/fly
python3 -B studies/validation/real_tree/run_panel.py "$PWD/work/fly" \
    --minimap2 "$(command -v minimap2)" --tevox "$PWD/tevox" --align-only --jobs 2
for target in Dm6 DroAna2 DroEre1 DroSec1 DroSim1 DroYak2; do
    file="dm3To${target}.over.chain.gz"
    curl -fsSL --retry 2 "https://hgdownload.soe.ucsc.edu/goldenPath/dm3/liftOver/$file" -o "work/chains/$file"
done
s=studies/validation/orthology
JOBS=2 bash "$s/replay.sh" work/fly work/chains work/run
diff "$s/results.tsv" work/run/results.tsv
```

The driver verifies the six chain files, prepares [fragment metadata](fragments.md),
rebuilds graph and targeted alignments and fits 16 combinations. The original
C graph and targeted supplement in the measured run used alpha.6. Only the
version strings of these components changed in alpha.7. Each base graph
has both strict and ordinary junction interpretations. Within the same BED
the chain projections are identical for both. Recomputing the second mode
from scratch reproduced the cached projections, logged changes and decoded
states byte for byte. Compressed file timestamps can differ between runs.

| Stage | BED | Extra coordinates |
|---|---|---|
| previous | original | none |
| fragment | joined | none |
| raw | original | paired chains |
| merged | joined | paired chains |

Each stage uses both `strict` (strict native junctions) and `plus`
(ordinary native junctions), and both symmetric compatibility and
polarized insertion inference. All stages include the alpha.6 targeted
supplement with polymorphic scope. The reference tree is used only for
scoring. The 200-draw reports use seed 17. An independent exhaustive
implementation in resample.py also tests 2,000 draws with seed 41.
It records non-singleton children of optimal roots, unique placements and
masking sensitivity. Uninformative rows remain in the sampling population.

To reproduce the per-locus trace, join accepted characters to the fragment
membership map through their own graph. Never compare generated locus IDs
across independently rebuilt graphs.

```bash
base=work/run
for mode in strict plus; do
    python3 -B studies/validation/orthology/evidence.py \
        --sites "$base/compare/merged-$mode/replicate.tsv" \
        --states "$base/merged-$mode/states.tsv.gz" --changes "$base/merged-$mode/changes.tsv" \
        --members "$base/merged/members.tsv" --output "$base/evidence-$mode.tsv"
done
```

[Linkage and family sensitivity](linkage.md) is included in the driver.
[Direct chains](direct.md) and [individual outgroup flank searches](outgroup.md)
are separate analyses. They include conflicts as well as unsupported
positions. The latter also describes the optional BLAST+ 2.16.0 check and
the more conservative sensitivity tree.
