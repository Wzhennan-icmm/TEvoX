# Empty-site verification and TE family sensitivity

The six Drosophila assemblies, merged annotation graph, and previously
observed species tree are the ones from [alpha.7](../orthology/README.md)
at 2b7c5cd. Reuse of this panel makes the real-data analysis exploratory.
Only the local simulation has a held-out partition. See the [protocol](design.md),
[Chinese analysis](../../../docs/INDEPENDENT.zh-CN.md), [all 25 possible
splits per run](results.tsv), [tree](figures/flies.svg) and
[Newick](figures/flies.nwk). A row absent from the optimal consensus can
still have support in resamples. The species tree enters only at scoring.

## Quick replay from alpha.8 validation archive

Use Python 3.8+ and new output paths. Unpack this release's validation
archive in the checkout as TEvoX-validation. The following commands require
no assemblies, aligners or third-party Python packages.

```bash
set -euo pipefail
s=studies/validation/independent
v=TEvoX-validation
mkdir -p work/replay
for k in combined refined; do
    p=work/replay/$k
    python3 -B "$s/families.py" --evidence "$v/$k/evidence.tsv" \
        --matrix "$p.matrix" --states "$p.states" --output "$p.json"
    cmp "$p.json" "$v/$k/families.json"
    python3 -B scripts/tevox_tree.py --states "$p.states" --method insertion \
        --outgroup droAna2 --seed 41 --bootstrap 2000 --output "$p"
    cmp "$p.matrix" "$p.matrix.tsv"
    cmp "$p.tree.nwk" "$v/$k/tree.tree.nwk"
    cmp "$p.splits.tsv" "$v/$k/tree.splits.tsv"
    python3 -B studies/validation/real_tree/score.py --tree "$p.tree.nwk" \
        --reference '(droAna2,((droYak2,droEre1),(dm6,(droSim1,droSec1))));' \
        --output "$p.score.json"
done
for k in strict plus; do
    python3 -B "$s/families.py" --evidence "$v/baseline/evidence-$k.tsv" \
        --output "work/replay/$k.json"
    cmp "work/replay/$k.json" "$v/baseline/$k.json"
done
python3 -B "$s/controls.py" --evidence "$v/baseline/evidence-strict.tsv" \
    --verified "$v/verified" --combined "$v/combined" --output work/replay/controls
for k in masked quality; do
    python3 -B "$s/families.py" --evidence "work/replay/controls/$k.tsv" \
        --output "work/replay/controls/$k.json"
    cmp "work/replay/controls/$k.json" "$v/controls/$k.json"
done
for k in dev holdout; do
    p=work/replay/$k
    python3 -B "$s/predict.py" --cases "$v/simulation/$k/cases.tsv" --output "$p.tsv"
    cmp "$p.tsv" "$v/simulation/$k/predictions.tsv"
    python3 -B "$s/challenge.py" score --data "$v/simulation/$k" \
        --predictions "$p.tsv" --output "$p.json"
    cmp "$p.json" "$v/simulation/$k/score.json"
done
```

The reduced tables intentionally omit extra state columns, so the tree
command reports unavailable checks. They preserve the accepted characters
for resampling. See [family and block resampling](families.md) for the
distinction between ordinary tree support and support requiring the same
unique IDs across all optimal trees. See [simulation](challenge.md) for
input generation, SHA-256, scoring, and the length-only control.

## Whole-genome replay

Use the [alpha.7 public data instructions](../orthology/README.md) through
generation of both evidence files to create work/fly and work/run, keeping
the complete merged-strict directory, merged membership with consensus
coordinates, and chains.tsv. Input hashes and tool parameters are in
the run.json files. Use Linux, minimap2 2.30-r1287 and NCBI BLAST+ 2.16.0
on PATH. No original assembly or UCSC chain files are redistributed.
Always take the states, probes, members, and evidence from the same graph.

```bash
set -euo pipefail
s=studies/validation/independent
base=work/run
m=$base/merged/genomes.tsv
g=$base/merged-strict
d=work/independent
mkdir -p "$d"
python3 -B scripts/tevox_verify.py --manifest "$m" --graph "$g" \
    --target droAna2 --output "$d/verified"
python3 -B scripts/tevox_refine.py --manifest "$m" --members "$base/merged/members.tsv" \
    --states "$g/states.tsv.gz" --chains "$base/chains.tsv" \
    --exclude-family DNAREP1_DM --output "$d/refined"
makeblastdb -in work/fly/droAna2.fa -dbtype nucl -out "$d/droAna2"
python3 -B "$s/new_outgroup.py" --manifest "$m" --refined "$d/refined" \
    --db "$d/droAna2" --output "$d/new"
python3 -B "$s/combine.py" --manifest "$m" --bundle "$base" --verified "$d/verified" \
    --new "$d/new" --refined "$d/refined" --output "$d/combined"
for k in combined refined; do
    cmp "$d/$k/evidence.tsv" "TEvoX-validation/$k/evidence.tsv"
done
```

The combined analysis keeps strict claimable calls after checking family,
body complexity and consensus overlap. It masks target chain-derived
empty cells unless verified. It may add locally supported states to
previously uncalled cells, subject to the same direct check for new target
empty sites and filtering of competing placements. The refined-only
control instead rechecks every empty and unannotated presence locally.
The masked control only checks old target empty calls. The quality control
further applies the body and consensus filters before adding new states.
All arms exclude DNAREP1_DM before tree fitting. The initial graph and
alignments are the same in all analyses of a given junction mode.
Using the main tree defaults with all families is still possible.

## Cross-checks and independent searches

- [Local paired comparison](check_real.md) generates work/junction-audit
  from the separate alpha.7 validation archive. To run the whole-genome
  filter on these 499 near-relative records, run
  `python3 -B studies/validation/independent/verify_near.py --manifest work/run/merged/genomes.tsv --direct work/junction-audit/direct.tsv --output work/near`.
  The production filter keeps original coordinates. This test evaluates
  which records survive, separately from the local estimator.
- [Additional search](extra_search.md) tests two-source evidence on the
  original graph. The validation archive also contains the exploratory
  gap search in a8gap/README.txt and the independent [Bergman Lab library](https://github.com/bergmanlab/drosophila-transposons/tree/master/current)
  screen in a8gap/curated/compare.sh. The latter uses two carriers per
  triple and verifies reference checksums. The 134 unclassified intervals
  in missing.tsv do not enter the tree.
