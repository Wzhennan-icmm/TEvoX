# TEvoX multi-stage projections, repeated loci and ancient fragments

[Chinese report](../../../docs/MULTIHOP.zh-CN.md) · [Design](design.md) ·
[Simulated panels](blind.md) · [Copy challenge](copy.md) ·
[Paired fragments](relic.md) · [Chromosome screen](renew.md)

## Reproduce alpha.13

From the source root with the matching validation archive extracted
alongside it, use Bash, Python 3.8+ and GNU sha256sum with a fresh output
path.

```bash
v=../TEvoX-validation
s=studies/validation/multihop
bash "$s/replay.sh" "$v" work13
```

This checks the input manifest, regenerates calls and audits from saved
alignments, fits six trees, checks three simulation panels and one
supplemental panel, and compares the copy, relic and chromosome decisions.
The archive does not redistribute genomes or the reference library.
Replaying saved alignments does not rerun whole-genome mapping or BLASTN.
The individual protocols list full-data procedures. Use minimap2
2.30-r1287 to reproduce fresh projections.

## Stage fresh panels

1. Prepare original F (long) and J (joined) templates, orient them to
   a single reference, and verify the first external panel with
   [the locator and reciprocal checks](../outgroups/README.md).
   First-leg seeds are a trusted input. Use a standard ten-column
   first-leg calls.tsv, one row per unmasked locus and seed, with at
   least two original sources including a matching state. Do not strip
   parent information from an assisted projection to reuse it as a seed.
2. Map original queries with 1,200 bp flanks directly to every target,
   retaining secondary hits and EQX CIGARs (`minimap2 -c --eqx`).
   Repeated `--direct` arguments allow different seed sizes for one
   target. Provide the original and seed FASTAs and each subsequent
   genome's FASTA. The groups table has a genome_id and group_id column
   for every external sample, including targets. Do not alias assemblies.
3. Group parallel targets in one `--stage`. They cannot use one another's
   coordinates. Each genome may occur in only one stage. The program
   maps all eligible earlier windows and audits their returns before
   adding accepted coordinates to the panel for the next stage.
   Alleles can change along each route.

```bash
tevox-multihop --templates panel.tsv --bridges seed.tsv --groups groups.tsv \
  --stage U,V --stage Z --direct U=U.paf --direct V=V.paf --direct Z=Z.paf \
  --fasta A=A.fa --fasta B=B.fa --fasta C=C.fa --fasta M=M.fa --fasta N=N.fa \
  --fasta U=U.fa --fasta V=V.fa --fasta Z=Z.fa --jobs 2 --output mapped
tevox-joint --mode indel --templates panel.tsv --outgroups groups.tsv \
  --bridges seed.tsv --calls mapped/calls.tsv --output rooted
tevox-relay --run mapped --groups groups.tsv --output review
```

Use the top-level `calls.tsv` for inference. Supply seed observations
separately. Rows preserve the original source union, direct_sources,
immediate (parents), intermediates (all ancestor references),
bridge_groups, stage and depth. A direct projection has depth 1 regardless
of its batch. Each forwarded interval increases the longest path by one.
A child and its ancestor cannot supply the sole pair of intermediate votes.
Distinct paths may still share ancestry. The joint model expands indirect
edges, rejects cycles and allows dependent observations only to veto
polarity. Removing any parent group removes its dependants. For matrix
input use `--dependencies` with locus_id, genome_id and intermediates.
Preserve all group assignments and upstream records.

Each stage includes forward projections, candidate ancestry, the return
alignment index, tracks and final audit. The coordinates.tsv file serves
only as an internal retrieval index. For a final call, both 1.4–5.4 kb
windows must return to two declared original genomes without a clear
contradiction anywhere in the available original or used external panel.
A longest path must return at every intermediate. Matches on different
incomplete paths fail. Set `--level three` or `--level four` to require
additional ordered subwindows throughout. Replay by replacing all FASTA
inputs with `--replay mapped` while retaining original templates, groups,
seed table and direct alignments. Coordinate checks do not authenticate
external alignments or sequence versions. Changed early decisions require
remapping later stages.

The optional `tevox-relay` re-examines unresolved default-path rows.
Two immediate matches must each have an ordered three-window return,
a complete supported route, and no sampling group in common between
their respective external ancestries. Clear three-window conflicts
veto. The original genomes are shared. Output in `candidates.tsv`
is for review only. Never forward these additions or count them as
independent phylogenetic observations.

## Fly comparison

The original direct data are from [alpha.11](../outgroups/README.md).
The seed file is the biarmipes, suzukii and eugracilis subset of the
[alpha.12](../bridge/README.md) five-species input. Both intermediate
and terminal panels retain all indels including unknowns. The comparison
on the old strict set uses exactly the same 519 short loci, linkage and
deletion masks. The four-window sensitivity column applies at the final
target only, keeping the preceding path panel fixed. The shallow control
uses only the starting three species. All fits use 2,000 bootstrap draws
with seed 41.

```bash
bash "$s/project.sh" "$v" my-run chain
p="$v/trees/chain_strict"
python3 -B scripts/tevox_joint.py --mode indel --templates "$p/templates.tsv" \
    --bridges "$p/seeds.tsv" --calls "$p/calls.tsv" --drops "$p/drops.tsv" \
    --outgroups "$v/inputs/groups.tsv" --output fit
diff -qr "$p/fit" fit
# With all FASTAs available use the whole assemblies.
bash "$s/project.sh" "$v" fresh chain work/fly work/polarity
bash "$s/project.sh" "$v" fresh shallow work/fly work/polarity
```

The pre-scoring predictor file hashes in frozen.sha256 refer to the
snapshot in commit f84880f. Version constants in dependencies were
updated at release. The separate relay.sha256 was captured at 1f1fb83.
The original B and C results motivated the supplemental D protocol.
