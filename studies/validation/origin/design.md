# Origin follow-up design

The target is a new family supporting a shared insertion, after DNAREP1_DM
and TART_DV exclusion. Keep the alpha.15 observations fixed, including
failed projections. Use all 270 long candidates and 23 short controls.
Keep the P10 single-control site outside that denominator. A short
configuration in both focal species cannot be upgraded to their TE insertion.

## Independent test at the homologous coding position

Start at the eight shared candidate introns from the alpha.15 RefSeq
audit. Use each focal species' annotated coding junction, in transcription
order. Compare the 20 amino acids on each side of the projected codon
boundary against every RefSeq translated CDS in the fixed 18 assemblies
in models.tsv. Require at least 32/40 identical residues, at least 14/20
on each side, a single genomic position with concordant calls from both
probes, same intron phase, and no competing isoform or nearby junction
within 12 nt. Treat missing, partial, conflicting or weak models as unknown.
Control positions are all offsets +/-1 through +/-12 coding nt from each
assessed position in other species. Do not count multiple isoforms as
replicates. These annotations may share prediction data or homology models.

Report counts of introns at this coding boundary separately from original
geometric long and short states. Compare the minimum cost of absence and
presence at the parent of the focal clade with unit costs, with more costly
gain and with more costly loss, under a conservative multifurcation and
a second, resolved backbone. Include leave-one-out checks. This conditional
diagnostic does not infer the species tree. It does not equate a retained
intron with an ancestral TE. U000824 is a follow-up selected in alpha.15.
These checks cannot serve as an independent discovery cohort.

## Decision boundaries

For an insertion review require two or more pooled outgroup groups
with matched, same-genome corroboration in both localization methods,
no opposing long state, an eligible family after the prior exclusion and
host audit, independent dispersed support and no unresolved splice
alternative. Check splice support and family evidence separately,
including when both are positive. Historic excluded sequence, ambiguous
family competition or unreviewed evidence cannot be treated as negative
controls or as new families. Do not use the topology score to tune either
the family search or the genetic state. Report separately unsupported
polarity, missing annotation, dual evidence, and unresolved positions.
