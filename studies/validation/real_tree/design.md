# Cross-species test protocol

Frozen before inspecting a real TE tree. The baseline is commit
`417561be98654d8f9ea39bcd0e17d8f44aa9b870` with default v2 graph inference,
Jaccard neighbor joining, 200 locus resamples, seed 17 and 70% contraction.
Use one primary minimap2 asm20 EQX alignment per unordered pair in manifest
order. No MCScanX, chromosome map or guide tree enters inference. The
predefined outgroup only orients the drawing. Compare nontrivial unrooted
splits, resolution, RF and quartet recovery against independent published
species relationships. Count missing branches as missed. Never turn unknown
states into absences.

- Development uses 5 Mb windows centered at 72% of the lengths of odd-numbered
  hg38 autosomes 1 through 19, with corresponding windows in six other
  primates. The interval center is mapped by UCSC liftOver chains. Select
  high-scoring chains without using TE content. Keep all qualifying SINE,
  LINE, LTR, DNA and RC annotations of at least 80 bp using RepeatMasker
  family. Exclude failed panels and report any failures.
- Confirmation holds out the same design on even chromosomes 2 through 20.
  Use the same species, different chromosomal regions. Combine by independent
  panel, prefix locus keys, keep genomic coordinates distinct. No pooling of
  independently numbered raw locus IDs or reuse of overlapping windows.
- A separate Drosophila panel tests generalization across clades and
  annotation sources. It has no primate liftOver ascertainment.
- Compare any changed estimator on identical TEvoX state matrices. Use an
  optional method based on local 2:2 patterns to limit terminal expansion
  bias if appropriate. Do not tune it using the confirmation data. Report
  the direction and size of the change, including discordance or ceiling
  effects. Retain the existing default until validation warrants a change.
