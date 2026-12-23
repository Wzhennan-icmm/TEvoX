# Validation protocol and interpretation

The six-fly panel and tree are known from the previous release. The real-data
comparison is exploratory. The validation partition of the separate mapping
simulation was reserved until the method and flags below were fixed. The
simulation verifies inference given alignment blocks. It does not evaluate
the chain builder or predict accuracy on real genomes.

## Inference

- RepeatMasker records are reconciled before constructing a graph. Keep a
  control run with the original BED. Hold the 15 genomic alignments fixed,
  rebuild the graph and regenerate polymorphic targeted windows after each
  change to the annotation. Use the same original v2 state table as the basis
  of both strict and standard targeted inference within each annotation set.
- Study all combinations of raw/merged annotations, native/extended
  coordinates, ordinary/strict junctions, and symmetric/polarized inference.
  Here native includes the alpha.6 TE-restricted alignment supplement.
  Strict junctions with the original annotations are the previous reported
  six-species baseline. No chain is used for independent confirmation if it
  contributed to inference.
- For new placement, use two unambiguous, gap-free chains of aligned blocks
  through one coordinate space. Use up to 220 bp per side, at least 50 bp
  of overlap on each, at least 60% identity, and at most 30 bp inset. Distinct
  chain records count separately even if their numeric identifiers coincide.
  Require a short residual interval for absence and direct sequence comparison
  for presence. Keep a one-way annotated hit unresolved. Extension mode can
  fill only uncallable single-copy cells with NO_SPANNING_ALIGNMENT.
- Tree inference uses only TE character states. All rooted binary topologies
  are candidates in the insertion model. Assign one point to a tree for
  each compatible locus with at least two presences and one confirmed empty
  site. Missing samples can fall on either side. Score only unrooted
  nontrivial edges shared by every optimal tree, each with at least three
  uniquely compatible loci on every optimum. Refit the same criterion in
  every bootstrap sample. Retain the previous 200 draws, seed 17, support
  threshold 70%. Root placement on droAna2 is for display, independent of
  the model search. Assess the same 15 quartet restrictions, incorrect
  splits and missing splits against the published six-species tree.
- Independently repeat 2,000 locus draws with seed 41. Examine linkage
  using proximity blocks and repeat-family deletion. These are post hoc
  stability checks. A reference-concordant topology does not prove that
  each TE was correctly localized.

## Locked mapping simulation

Use [simulate.py](simulate.py) with holdout seed 2948173 and the frozen
[scorer](../distant/score.py). Run chain-only inference on both samples
without a prior graph. Score all 504 A members. See [simulation.md](simulation.md).
The development set had 72/72 correct calls and 96/96 abstentions on traps.
Input partition SHA-256 is 8af929c55f5a85b24447d18d44387bedd5c6e083fef5a8f5b0176a9f6842d8b8.

File SHA-256 recorded before running holdout inference:

```
1b653b693ff979791c57f1e717e34f3059e6083cf7d006ca0607248da26949d8  scripts/tevox_orthology.py
69bc564d8e8e412cb05adb0daa1046c4777f132bc0801b8df3c5dbc3fe07e6f8  scripts/tevox_chains.py
1bd6eeda4df522f9de8c166cfe706a002e97f841c7286048a4c1ca83dc024065  scripts/tevox_fragments.py
1cefa7ca8f56f98decb74c7b0d0d0de0e93a2a89f8d50c41a44aed92bcb2867d  scripts/tevox_compatibility.py
b3d27702300b4829e0f8ddecb0a445b8e231986ecc880b9f5cffa2a8e71d6b00  scripts/tevox_tree.py
9cf02162b48e9d61046952a665e79dba25e497b773c7c21677bacdedae62acb7  studies/validation/orthology/simulate.py
28e67fdd65650d1646d016e0e10fc3f88bcffc0599ffa7ea758930b3f54ec2e3  studies/validation/distant/score.py
```

## Packaging notes after scoring

For Python 3.8 support the release generator replaces str.removeprefix
with equivalent slicing. It also checks the original decoded files so
that zlib encoding differences alone do not invalidate the simulation.
Both original partition hashes above were reproduced locally. The only
change to the frozen orthology engine was deleting an empty line at EOF.
The original source manifests remain in the validation archive.

Release SHA-256 values

```
1168969192f9a5d3ef853ca16516443e75de8b4d6b9409cdcbbc366fe6e08779  studies/validation/orthology/simulate.py
577c583eb6f5d3d44f4397f58d285d0930aa6c2f65eb569f41e85ab40f200949  scripts/tevox_orthology.py
```
