# Ancestral flanks and library-independent discovery

[中文结果](../../../docs/ANCESTOR.zh-CN.md) · [Design](design.md) ·
[Simulation](blind.md) · [Genome checks](genome.md) ·
[Long alleles](indels.md) · [Repeat discovery](denovo.md)

## Install and reproduce

Use matching source and validation archives. From the source directory
with Bash, GNU sha256sum and Python 3.8 or later, use a new output path.

```bash
s=studies/validation/ancestor
v=../TEvoX-validation
bash "$s/replay.sh" "$v" work14
```

This checks the file manifest and recomputes calls from the archived
alignment records, the simulated comparisons and controls, joint trees,
repeat decisions and the overlap with insertion candidates. It uses the
archived query identifiers, digests, projected sites and local repeat
statistics. Genome FASTAs and external TE libraries are omitted. The
simulated root sequences in the validation package are artificial.

For fresh projections, build the C++17 engine and install the commands.

```bash
make install-ancestor PREFIX="$HOME/.local"
export PATH="$HOME/.local/bin:$PATH"
tevox-ancestor --help
tevox-denovo --help
```

Use minimap2 2.30-r1287 for fresh mapping. The Python commands, including
offline replay modes, are also installed by plain `make install`. Provide
`--aligner /path/to/tevox-ancestor-scan` for a separately built engine.
The repeat studies used BLAST+ 2.16.0. For a new sample follow the
[staged workflow](../multihop/README.md). Reuse the templates, masks
and exact same assemblies from a completed multihop run.

```bash
tevox-ancestor --run mapped --stage 2 --target Z --templates panel.tsv \
  --groups groups.tsv --fasta A=A.fa --fasta B=B.fa --fasta C=C.fa \
  --fasta M=M.fa --fasta N=N.fa --fasta U=U.fa --fasta V=V.fa \
  --fasta Z=Z.fa --jobs 2 --output checked
```

Supply each target explicitly. Use `--mask Z=intervals.bed` for previous
exclusion masks and repeat `--templates` for additional template sets.
Original samples belong in the templates, external samples in groups.tsv.
Reconstruction never uses the target, an earlier member of its sampling
group or an accepted observation from the same stage. The original
stage is a trusted input. In replay mode, use `--replay checked` instead
of FASTAs. The lineage and return indices protect coordinate identity,
but cannot establish authenticity of an external mapping file.

## Projection and decision rules

1. Extract oriented 1,200 bp from each side, separately. Exclude truncated
   windows, invalid alphabet and unknown bases in the proximal 64 bp or
   core. Align outward from each cut to the lexicographically first
   eligible original leaf for the inner node and first eligible external
   leaf for the outer node. The 64-base band uses affine gap scores and a
   free distal end. Low scoring projections contribute no bases. The
   pivot fixes the columns. A deletion in the pivot remains unmodeled.
2. Score each column using uniform priors and JC69 transition probabilities
   on a star of original samples. The external model joins that star to
   sampling-group nodes. A leaf edge has length 0.055, the inner stem 0.16,
   and each external stem 0.10 substitutions per site. These are fixed
   working values. The model does not infer a phylogeny or divergence
   times. Require two inner bases for the inner node, two observed external
   groups for the outer, and posterior probability at least 0.60. Mask
   other columns with N. Each flank must retain 360 called positions.
3. Compare native alleles and ancestral probes with minimap2 using
   `-x asm20 -k12 -w5 -A2 -B3 -O6,24 -E2,1 -m35 -n3 -s60 -p0.35 -N15 --eqx -c`.
   Test both a join and an observed long core on inferred flanks. The core
   is chosen deterministically, preferring a donor from the corresponding
   panel. Probe agreement cannot infer gain versus loss. Require a native
   observation of the proposed geometry, a concordant probe, agreeing
   coordinates, two observed sampling units spanning the cut or supporting
   both distal bands, and support on both sides. Apply the existing
   small-gap correction. Competing spans, earlier explicit conflicts,
   masks and inconsistent distal bands veto the call. Final coordinates
   use only real observations. Check `observed` for the actual explicit
   spans and `bilateral` for donors with two distal bands.
4. Independently align the two nonoverlapping target flanks 1.4–5.4 kb
   away. Require bilateral returns to at least two original contributors
   plus a complete longest path through any intermediate dependencies.
   Reject contradictory window order or conflicts. Do not promote
   supplemental relay hits. `return/calls.tsv` is an intermediate table.
   `calls.tsv` lists additions only, `combined.tsv` includes original
   acceptances of the selected targets, and `review.tsv` is kept separate.
   `roots.fa` stores flanks in the common orientation, left then right.
   Record the original observations for earlier stages and seed groups
   alongside this stage in topological order when using `tevox-joint`.
   Dependent observations are veto-only.

## Fly study

The previous [fly panel](../multihop/README.md) supplies original groups
and placements. With the validation inputs available, run the following
to remap from the corresponding five ingroup and seven outgroup assemblies.
Use the same FASTA names as in the previous release.

```bash
mkdir fresh
for m in middle real long alternate; do
    bash "$s/project.sh" "$v" fresh "$m" work/fly work/outer
done
```

`middle` and `real` use the two stages independently. `long` uses the
unannotated long-allele panel with the direct locator and reciprocal
baseline adapted by input_stage.py. `alternate` is an exploratory refit
of elegans alone. It rechecks and omits 64 entire records identical to
unique chromosome intervals for this run only. The original assembly
is unchanged. The inherited call coordinates and prior vetoes stay in
force. Reported observations in that arm can overlap the primary set.

The primary comparison uses the same 519 short-indel controls, exclusion
windows, 50 kb linkage blocks, 2,000 bootstrap replicates and seed 41 as
alpha.13. The strict and far subsets answer separate questions. The
far subset selects loci with a verified distant placement and retains
all seven outgroups for inference. The overlap of both filters is
`far_strict`. The `restricted` arm adds only calls with at least two
observed sources at the boundary and successful four-window returns.
`terminal` updates the two distant targets only. `both` updates both
stages. None of these short-indel trees establishes TE identity.

The exploratory alternate assembly fit is stored in `sensitivity/`.
The additional `tight/` fit requires two observed spans and four-window
confirmation for additions to that fit. Neither is pooled with the
unmodified-assembly analysis. The joint review of the long alleles is in
`evidence/long.tsv` and its alternate counterpart in `evidence/alternate.tsv`.
