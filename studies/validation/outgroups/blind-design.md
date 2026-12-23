# Outgroup localization challenge, alpha.11

This protocol is fixed before any alpha.11 predictions are inspected. The
simulator and scoring code are developed separately from the locator. Neither
the truth nor the scoring labels are inputs to any predictor. This is a
synthetic holdout, not evidence of measured accuracy on biological genomes.

* Seed 846217. Each locus has four or five extant source sequences, at least
  two of each configuration, drawn from the same ancestral flanks. Every
  template provides 1,200 bp per flank and is already in the same orientation.
  Queries are inferred body length or zero. Single random source substitutions
  span 2–7%. Short indels occur at low frequency in the flanks. GC varies by
  locus. Contig IDs, order and source-state assignment are randomized.
* Cross 8%, 16%, 24%, 32% baseline target substitution probabilities with
  body lengths in 10–15, 16–29, 30–79, 80–220 bp, both target orientations,
  and both target states F (body retained) or J (flanks joined). Two distal
  segments per side are under stronger conservation. Include small flank
  indels and body substitutions. A nominal state on an uncallable control
  describes the sequence before disruption and has no credit in scoring.
* In each of 64 cells, four replicates each of ordinary placements, placements
  with an extra near-junction flank indel, and placements with a competing
  partial copy retaining the inner flanks but unrelated distal sequence.
  These give 768 callable loci. The designated complete copy is the only
  valid placement. Include two replicates each of six negative controls in
  each cell (768 negatives): two indistinguishable complete copies, two
  complete copies with opposite states, flanks split across contigs, missing
  central assembly sequence, an unrelated longer allele, and a local-window
  decoy with unrelated distal flanks. No placement should be accepted on
  these controls. The local-window decoy deliberately tests a case where
  proximal alignments give plausible but insufficient evidence.
* Align the same sequence sets with minimap2 2.30, asm20, EQX, settings from
  alpha.10, k15/w9 and k11/w5 separately. Compare both previous rules and
  the new method on the same files. Also test the new method with both PAFs
  together. All loci, including those with no alignment, remain in the
  denominator. No masks or prior taxonomic relationships are provided.
* Primary correctness requires the designated contig, orientation, F/J and
  both endpoints within 5 bp of truth. Report exact endpoints separately.
  A wrong placement is both a false call and a missed truth. Precision =
  correct / all calls, recall = correct / 768, F1 = twice correct / (768 +
  all calls). Report both negative-control call rate and false J calls
  independently, stratify by state, orientation, divergence and test case,
  and use paired locus bootstrap, 2,000 replicates, seed 41, for differences
  in F1 and precision versus both old k11 modes. Repeated alignments for
  the same locus are never counted as independent replicates.
* Any post-hoc revisions must be labelled separately from the first run.
