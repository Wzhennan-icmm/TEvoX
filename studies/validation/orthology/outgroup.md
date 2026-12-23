# Direct placement checks for the droAna2 additions

These are post hoc checks of existing coordinates using the same assemblies.
Neither check changes an input state, tree, or scoring parameter. Neither
uses dm3, a chain file or a species tree to place the flanks. A matching
location alone cannot verify whether a TE is present or absent.

## Frozen cohort

Use every droAna2 row of the merged run's `changes.tsv`. All 728 started
as `UNCALLABLE` with `NO_SPANNING_ALIGNMENT` in the fragment-only graph.
For each locus, intersect the graph's single-copy, claimable annotated
source members with `probes.tsv.gz` by exact member ID, genome, target,
call type, target contig and both chosen endpoints. Require the genomic
source coordinates to agree with the merged BED. When the same coordinates
were reported more than once, take the lexicographically first
`(strand, source, member)` before alignment. This respects the production
strand tie break and prevents repeated attempts at the same locus.
There was one exact source for 676 calls, two for 46, three for five and
four for one. The 728 selected sources were dm6 (77), droEre1 (177),
droSec1 (175), droSim1 (65) and droYak2 (234).

Align left and right genomic sequences as separate forward-strand FASTA
queries against all 793 retained sequences in the study's droAna2 FASTA.
Both checks use minimap2 2.30-r1287 with the same settings.

```sh
minimap2 -x asm20 -k11 -w5 -m30 -n3 -s40 -p0.5 -N5 -c --eqx -t 2 droAna2.fa flanks.fa
```

Count only paired columns (`=` and `X`) as aligned bases. Use the target
end of a plus-strand left hit or a minus-strand right hit, adding the
unmapped distance to the junction. For the other two combinations use
the target start and subtract the distance. Compare with the corresponding
half-open TE endpoint. Determine placement eligibility before checking the
predicted contig, strand or endpoints. If either side is ineligible, the
pair is missing. A conflict requires two eligible sides with at least one
disagreement. The audit file retains each side's status independently.

The requested informative subset contains at least two `1` calls and at
least one `0` in the merged strict insertion matrix. It contains 13 of
the 728 additions, all empty. Six unannotated calls excluded from that
matrix as `REUSED_POSITIVE` remain in the overall denominator. This
subset criterion alone does not ensure a resolved quartet.

## Junction placement

Use the 1,000 bp immediately outside each end, excluding the annotated TE.
All 1,456 sequences were full length. Require exactly one primary alignment
per flank, MAPQ 20–254, at least 80 paired bases and no more than 40 bp
unaligned at the TE-facing end. Both flanks must match the predicted
contig and strand and land within 100 bp of their respective endpoints.

| Added state | Total | Both match | Conflict | One eligible | Neither eligible |
|---|---:|---:|---:|---:|---:|
| Empty | 151 | 2 | 0 | 20 | 129 |
| Unannotated presence | 577 | 19 | 0 | 174 | 384 |
| All | 728 | 21 | 0 | 194 | 513 |
| Informative subset | 13 | 0 | 0 | 0 | 13 |

Bilateral support covered 2.9% of the cohort. The other 707 could not be
checked bilaterally. Most individual flanks failed because of excessive
clipping (574), no primary (290) or multiple primaries (210). The
informative subset had no usable pairs. These results cannot establish a
global accuracy estimate or independently validate an outgroup split.

## Separate neighborhood control

Freeze the same 728 source members and predicted targets from `cohort.tsv`.
Skip the first 500 bp outside each junction and use the following 4,500 bp
on that side. All 1,456 windows were full length. For each side retain
primary hits with MAPQ 20–254 and at least 200 paired columns. Choose the
longest by paired columns before checking its placement. Abstain on a tie.
Extrapolate from the inner aligned boundary by 500 bp plus the remaining
unaligned query end. Require both estimates to be within 2,000 bp of the
respective predictions. On the expected target contig and strand, the
lower aligned block must end at or before the predicted start and the
upper block must start at or beyond the predicted end. Reverse the block
order on the minus strand. This tests the surrounding genomic neighborhood.
The 500 bp exclusion and 2 kb tolerance preclude breakpoint validation.

| Added state | Total | Both match | Conflict | One eligible | Neither eligible |
|---|---:|---:|---:|---:|---:|
| Empty | 151 | 73 | 5 | 47 | 26 |
| Unannotated presence | 577 | 380 | 29 | 123 | 45 |
| All | 728 | 453 | 34 | 170 | 71 |
| Informative subset | 13 | 7 | 1 | 4 | 1 |

The flanking neighborhoods matched for 453 of 487 comparable pairs
(93.0%) or 453 of all 728 projections (62.2%). Among 170 pairs with only
one usable side, eight showed a unilateral disagreement. In the informative
subset, TEL105895 failed the bilateral check because its left estimate
differed by 3,489 bp. Two incomplete pairs also had one-sided disagreement,
TEL036119 on contig and TEL061025 on distance. No disagreements were used
to change the primary run.

## Reproduction

Run from the repository root after generating the frozen inputs. Keep
`insertion.excluded.tsv` beside `insertion.matrix.tsv` to account for
every omitted matrix row. Both output directories must be new.

```sh
base=work/run
scripts=studies/validation/orthology
manifest="$base/merged/genomes.tsv"
matrix="$base/compare/merged-strict/insertion.matrix.tsv"
mm=minimap2
out="$base/outgroup"
python3 -B "$scripts/audit_outgroup.py" --manifest "$manifest" \
  --states "$base/fragment-strict/graph.states.tsv.gz" --prod "$base/merged-strict" \
  --matrix "$matrix" --minimap2 "$mm" --output "$out"
python3 -B "$scripts/neighborhood.py" --manifest "$manifest" \
  --cohort "$out/cohort.tsv" --matrix "$matrix" --minimap2 "$mm" \
  --output "$out/neighborhood"
```

Each directory includes the frozen source assignments in `cohort.tsv`,
the two independent queries per locus in `flanks.fa`, `direct.paf`,
`minimap2.log`, the full `audit.tsv`, the subset `informative.tsv` and
`summary.json`. The SHA-256 digests of the two audit tables are

- Junctions `4f3e521d938dd8a03417152648004ff4d2100b85f8da0df8054752c1ca8143d5`
- Neighborhoods `46446427212ad296299a8c27f00d47906b184fc4d60f0cfffa0f11c05bbebdf6`

## Additional direct test of the 151 empty-site predictions

The junction check above had no eligible pairs at informative sites. In a
separate post hoc analysis we used NCBI BLAST+ 2.16.0 on the same 1 kb
flanks. We included **all** 151 outgroup empty predictions. Each query
was searched against all 793 droAna2 sequences. We used blastn with word
size 9, DUST, E-value at most 1e-6 and up to 1,000 subjects. We retained
HSPs with at least 80 paired bases and at most 40 bp unaligned at the
inner end. Choose the highest bit score before comparing with the predicted
position. Abstain if an alternative location, orientation or cut more than
100 bp away scores within 10 bits. Extrapolate inner clipping without gaps.
Both estimates must be on the expected contig and strand and within 100 bp
of their respective endpoints. A near join additionally requires an absolute
distance of at most 12 bp between the estimated cuts.

Of 151, 16 had near joins, five agreed on location only and 130 could not
be resolved bilaterally. Two of the 13 informative loci had near joins
(TEL081711 and TEL136699, signed gaps −1 and −2 bp). Eleven were unresolved.
This test reuses assemblies and query flanks. Local agreement does not
prove absence or validate the entire inferred tree.

```sh
scripts=studies/validation/orthology
base=work/run
out="$base/outgroup"
makeblastdb -in work/fly/droAna2.fa -dbtype nucl -out "$base/droAna2"
python3 -B "$scripts/blast_check.py" --audit "$out" --db "$base/droAna2" --output "$out/blast"
OPENBLAS_NUM_THREADS=1 python3 -B "$scripts/outgroup_sensitivity.py" \
  --compare "$base/compare/merged-strict" --neighborhood "$out/neighborhood/audit.tsv" \
  --blast "$out/blast/audit.tsv" --output "$base/sensitivity.json"
mkdir "$base/restricted"
python3 -B "$scripts/restrict_empty.py" --states "$base/merged-strict/states.tsv.gz" \
  --blast "$out/blast/audit.tsv" --output "$base/restricted/states.tsv.gz"
python3 -B scripts/tevox_tree.py --states "$base/restricted/states.tsv.gz" \
  --method insertion --outgroup droAna2 --seed 17 --bootstrap 200 --output "$base/restricted/insertion"
```

The following sensitivity tests mask new outgroup observations only, leaving
all other cells fixed. Refit on 2,000 whole-matrix samples at seed 41. The
column headed 'trio' is dm6 + droSim1 + droSec1. The final two columns
are droEre1 + droYak2 and droSec1 + droSim1. These are diagnostics on a
known panel. No alternative run replaced the primary result.

| Source of retained observations | Kept among 13 | Informative | Trio % | Ere/Yak % | Sec/Sim % |
|---|---:|---:|---:|---:|---:|
| Primary | 13 | 147 | 100 | 77.75 | 100 |
| Exclude bilateral neighborhood conflicts | 12 | 146 | 99.95 | 72.65 | 100 |
| Also exclude unilateral disagreements | 10 | 144 | 99.4 | 68.4 | 100 |
| Only matching neighborhoods | 7 | 141 | 99.25 | 49.95 | 99.95 |
| Only BLAST near joins | 2 | 138 | 84.8 | 50.05 | 98.1 |
| Mask all 13 | 0 | 136 | 69.4 | 48.4 | 88.35 |

The restricted tree uses the original command with 200 draws, seed 17.
It masks all 135 new outgroup empties without BLAST near joins, including
those outside the informative set. New presences and old states stay fixed.
