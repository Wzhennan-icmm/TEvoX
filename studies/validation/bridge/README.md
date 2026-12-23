# Intermediate references and local synteny

[Chinese report](../../../docs/BRIDGE.zh-CN.md) · [Design](design.md) · [Freeze](freeze.md) ·
[Holdouts and long decoys](blind.md) · [Return tests](return.md) · [TE study](te.md)

## Reproduce alpha.12

Use Python 3.8+ (validated with 3.12.14), Bash and a new output directory.
The archive is separate from the source zip. Extract them beside one another
and start at the source root. No genome download is required for replay.

```bash
v=../TEvoX-validation
s=studies/validation/bridge
bash "$s/replay.sh" "$v" work12
```

This compares the three mapping routes, their return alignments, the
production checker at each level, 24 joint fits, TE decision tables, both
held-out simulations, the pilot and two paired return stress controls. It
reuses alignments and upstream annotations. See the linked protocols for
rebuilding upstream inputs, including tools, reference accessions and the
limits of that replay. The first leg is the intersection of the alpha.11
distal and return calls. Keep only the five intermediate species.

```bash
awk 'NR==1 || ($2!="droAna2" && $2!="elegans")' "$v/old/both.tsv" | cmp - "$v/fly/bridges.tsv"
awk 'NR==1 || $1~/^S/' "$v/fly/bridges.tsv" | cmp - "$v/fly/short.tsv"
```

The following smaller example reconstructs the full short-indel result.
Use installed commands or the equivalent scripts. All output directories
must be new. Positions use zero-based, half-open coordinates.

```bash
b="$v/old/baseline"
python3 -B scripts/tevox_bridge.py \
    --templates "$b/short/calls.tsv" --templates "$b/indels/calls.tsv" \
    --bridges "$v/fly/bridges.tsv" --groups "$v/fly/groups.tsv" \
    --direct "droAna2=$b/panel/droAna2.paf.gz" --direct "droAna2=$b/outer/droAna2.paf.gz" \
    --direct "elegans=$b/panel/elegans.paf.gz" --mask "droAna2=$v/old/masks/droAna2.bed" \
    --via "droAna2=$v/fly/droAna2.paf.gz" --via "elegans=$v/fly/elegans.paf.gz" --output candidate
python3 -B scripts/tevox_bridge_check.py \
    --templates "$b/short/calls.tsv" --templates "$b/indels/calls.tsv" \
    --calls candidate/calls.tsv --bridges "$v/fly/bridges.tsv" \
    --replay "$v/recheck" --level path --output verified
python3 -B scripts/tevox_joint.py --mode indel --templates "$b/short/calls.tsv" \
    --calls verified/calls.tsv --bridges "$v/fly/short.tsv" \
    --outgroups "$v/old/study/both_checks/outgroups.tsv" \
    --drops "$v/old/study/both_checks/drops.tsv" --output inferred
diff -qr "$v/trees/new_path_all/fit" inferred
```

Here every verified return is short. In other data keep both the verified
calls and first-leg observations on exactly the template panel of interest.
The `trees/new_path_strict` panel uses the previously screened set of
519 short indels. To refit that panel alone from a matrix:

```bash
p="$v/trees/new_path_strict"
python3 -B scripts/tevox_joint.py --mode indel --matrix "$p/matrix.tsv" \
    --positions "$p/positions.tsv" --outgroups "$p/outgroups.tsv" \
    --dependencies "$p/dependencies.tsv" --drops "$p/drops.tsv" --output strict
diff -qr "$p/fit" strict
```

## Work with new genomes

1. Generate direct ingroup templates and locate their intermediate
   placements with [tevox-locate and tevox-reciprocal](../outgroups/README.md).
   Use the same panel, alleles, masks and pre-oriented query names throughout.
   Only use independently checked **one-hop** calls as intermediates. Each
   row needs at least two original sources including a same-state template.
   A template is an aligned length allele with both junction and full states
   in the input. TE family identity must be evaluated separately.
2. Align the same original queries against the distant targets to obtain
   `--direct` PAFs. Either build those with minimap2 2.30 `-c --eqx`
   retaining secondary hits, or use the PAFs that tevox-locate produces
   in FASTA mode. Supply intermediate PAFs with `--via` or map them from
   their assemblies with `--fasta`. In the latter case supply every used
   intermediate and every direct target. The script extracts an oriented
   1,200 bp window on each side (configurable), plus the allele, and runs
   minimap2 at k11/w5. `--groups` has columns genome_id and group_id for
   intermediate samples. A related pair may share a group. Keep the same
   assignment for the final fit. Do not alias the same assembly as two
   independent genomes.
3. Check both distant sides against the original source genomes **and**
   every intermediate used in the accepted paths. Use the same FASTAs
   and orientation conventions. The following names are examples.

```bash
tevox-bridge --templates loci.tsv --bridges first/calls.tsv --groups intermediates.tsv \
    --direct D=D.k15.paf --direct D=D.k11.paf --mask D=D.bed \
    --fasta M=M.fa --fasta N=N.fa --fasta D=D.fa --output forward
tevox-bridge-check --templates loci.tsv --calls forward/calls.tsv --bridges first/calls.tsv \
    --fasta A=A.fa --fasta B=B.fa --fasta C=C.fa --fasta M=M.fa --fasta N=N.fa \
    --fasta D=D.fa --level path --jobs 2 --output returned
tevox-joint --mode indel --templates loci.tsv --bridges first/calls.tsv \
    --calls returned/calls.tsv --outgroups all-outgroups.tsv --output tree
```

### Acceptance and audit

The bridge is a second query in a shared coordinate frame. A joined
intermediate may project to a full target or vice versa. The median
original body length sets the expected target length. A seed is never a
new source. The predictor first checks the original alpha.11 direct
placements. A trusted opposing state or displaced bridge vetoes a direct
call, with one narrow same-state offset exception documented in
[the freeze](freeze.md). For unresolved crossings a single 1–4 bp gap
3–16 bp away can be accounted for only if separated from the boundary
by exact matches. A central gap is left intact.

New rescues need at least two source units with agreeing orientations,
alleles and coordinates within 8 bp, one matching native template, and
consistent flanking anchors. Direct genomes and intermediate sampling
groups are different alignment units. A group of bridges does not create
corresponding new phylogenetic votes. Inner windows cover 115–465 bp,
outer windows start at 535 bp. Minimum widths are 80 and 110, with
at least 52 exact bases and 57% identity per query base. An anchor
projects within 65 or 220 bp, respectively. Join nonoverlapping anchors
on the correct side, with displacement differences ≤190 bp, allowing
source changes and retaining their order. Reject discordant high-quality
anchors. For every accepted call, including original direct ones, at
least one outer alignment must reach 75% of a flank. These windows can
be parts of one alignment. They do not prove independent homology.

* `spans.tsv` contains projected boundaries, native state, route, run,
  body support and whether small-gap correction was used. `anchors.tsv`
  lists candidate anchor geometry and the four selected positions for
  rescued paths. Unselected or unevaluated fields can be empty. Existing
  direct calls need no new chain. `audit.tsv` records original status
  and final decision for every template locus. `calls.tsv` contains the
  forward **candidates** and traces original sources, directly aligned
  genomes, named intermediates and sampling groups. DIRECT, SYNTENY,
  MIXED and BRIDGE describe evidence used. Compare to direct-only results
  to identify sites that actually required a bridge.
* `tevox-bridge-check` returns the disjoint 1.4–5.4 kb windows. Forward
  flanks should remain below 1,400 bp for disjointness. The default path
  level requires two bilateral returns among declared original sources,
  two among all original genomes with coordinates (these sets overlap),
  and at least one bilateral return to a used intermediate when present.
  Clear contradictions veto. Levels three and four additionally check
  the count and physical order of 2 kb half-windows. See [return.md](return.md).
  The checker writes an index, PAFs, source tracks, windows, flanks,
  decisions and filtered calls. Replay checks index equality but cannot
  verify that assemblies with the same IDs have identical sequences.
* `tevox-joint` keeps intermediate-assisted observations as conflict vetoes
  only. They cannot meet the independent group threshold. Removing a
  parent group also removes any dependent observation. In direct input
  mode, the calls table carries the dependency metadata. Use `--bridges`
  to include first-leg observations. List every intermediate and target
  in the outgroup table. For matrix input preserve `--dependencies`
  (header locus_id, genome_id, intermediates with comma-separated IDs).
  A binary matrix alone cannot encode this information. If dependencies
  occur, groups.tsv separates independent_used and veto_only_used. The
  used column counts observations on informative rows, not independent
  votes. Nested intermediate paths are rejected.

The pre-scoring digests in frozen.sha256 can be checked against the snapshot
preserved in commit `44196b3`. The release adds an input check against
nested bridge rows, and the locator version constant was updated. No
threshold changed. Replaying final code against the archived tables
checks these changes for output equivalence.
