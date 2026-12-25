# alpha.23 design for the two known conflicts

F0023 and F0024 were selected in alpha.22 because each already had several
opposite-length records. Reuse of that panel is exploratory. Preserve
F0019, F0006, F0026, F0014, F0022 and all remaining long-interval queries.
The initial calls, CIGAR sizes and the two subjects of this audit were
known at design time. Keep the previous defaults and phylogeny unchanged.

* Use primary alignments and existing read filters. For long intervals
  of 100–1000 bp require two non-overlapping 21-mers matching exactly and
  unique on both strands of the full reference on **each** arm. Use bases
  25–600 (one-based distance) from the cuts, excluding the nearest 24.
  Short-like support needs both spans within 25 bp of zero, at most 10%
  matched body, and one deletion of size within 10 bp of the cut distance
  starting within 10 bp of the first cut. Count exact deletion equivalence
  by shifting the two cut coordinates together across identical bases.
  Report this stricter property separately. No inference about missing
  read bases. Long-like support retains the original body match criterion.
* Count at most one observation per molecule, group transitive endpoint
  duplicates (both ends within 20 bp), exclude groups with both orientations
  or conflicting lengths. Keep distinct samples separate. Require three
  groups with both directions per length to report a within-sample mixture.
  Check stricter host word counts and each orientation separately. Do not
  pool singletons from different samples. A single low-count opposing
  length blocks an unqualified single-state interpretation.
* Test linked host mismatch patterns using all usable flanking positions
  31–2000 bp either side, scoring only = and X calls, dropping positions
  with fewer than 80% measurements or fewer than 2 calls in either class.
  Labels are withheld during column selection. Compare mean squared
  differences of the two mismatch rates with all permutations of the
  observed group sizes. Use both arms combined for the primary statistic
  and report two-locus Holm correction. Also check each arm, leaving out
  individual records, and 1 kb and 4 kb windows. These are diagnostic
  comparisons conditional on selection, with no test of population
  frequencies, no access to the alternate nucleotide and no assumption
  that a mixture establishes an individual genotype.
* Synthetic checks include mixtures, pure samples, opposing samples,
  molecule duplicates, single-strand observations, shifted deletions,
  and repeated flanks. Report all outcomes without tuning on the fly labels.

## Simulation follow-up

The original offset controls (+55 bp) revealed that failure of a proximal
arm check hid competing shifted deletions. Preserve the measurements from
before this change in controls/before_offset.tsv. Flag high-quality
placements with two verified arms and a deletion within 10 bp of the
target size but displaced within 100 bp of the first cut when local
support fails. These reads can trigger review only. Freeze the resulting
classifier for a second run (seed 772133, ten new random hosts per
scenario, offsets ±25–95 bp), without changing the original read criteria.
