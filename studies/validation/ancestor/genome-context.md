# Exploratory spatial check after observing sparse spanning coverage

Only one endpoint had any spanning WGA row and none passed the primary
criteria. As a separate spatial diagnostic, independently select the
nearest primary anchor upstream and downstream of each source template.
Minimum anchor length 500 bp on both genomes, MAPQ 40–254, gaps from
the source allele at most 100 kb each. Flag equally near candidates
as ambiguous. Use no target call to select anchors. Require the same
target scaffold and strand and compatible order. The interval between
the two anchors must differ from its source length by no more than the
larger of 2 kb and 30%. Do not interpret an unavailable or rearranged
flank pair as confirmation or as locus conflict.

Compare the full predicted interval with the bracketing target range,
on the corresponding strand. Any contradicting qualifying bracket takes
precedence. Report bracket widths and deviations from linear interpolation
only as regional measures. Do not use interpolation as cut truth or
promote a regional check to an accepted insertion or a confirmed empty site.
