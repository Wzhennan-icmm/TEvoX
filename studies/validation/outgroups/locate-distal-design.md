# Distal sensitivity extension, alpha.11

Defined after the initial synthetic challenge exposed false calls on
duplicated central windows. Preserve the frozen local calls, their filters
and their interpretation. Freeze this separate test before the second
synthetic evaluation or scoring these calls on trees.

* Use the same input PAFs. For each accepted locus, inspect each contributing
  source across all supplied seed settings. Count exact matches at query
  distances beyond 500 bp from the inner boundaries on each side, whether
  the original spanning alignment continues or another primary alignment
  provides the distal anchor. Use only primary MAPQ 40–254.
* Require ≥120 aligned query bases in the distal interval on a single
  alignment with ≥80 exact matches and ≥55% exact matches per query base.
  Infer the boundary coordinate from the median offset of those matches.
  Require agreement with the local crossing on target contig, orientation,
  projected side, and projected position within 250 bp. A qualified
  discordant distal anchor vetoes the call.
* Require distal confirmation on both sides, involving at least two
  distinct contributing template genomes in total. Multiple mappings from
  the same template are not independent. Distal evidence from the original
  PAF is a positional consistency check, not reciprocal mapping validation.
