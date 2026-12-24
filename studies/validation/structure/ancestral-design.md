# Conditional host reconstruction, alpha.20

Frozen before running the synthetic panel. Project onto the observed short
haplotype (dm6 in MARINA). Exclude both long alleles from every vote. Require
a unique forward local mapping tied to a verified arm for a column to count.
For a deep call require the same allele in at least two external groups with
at least two thirds of non-conflicting group votes, and a short-lineage
witness. For a junction require two external groups with physical, single-HSP
coverage of the 24 central bases, both inner anchors and a consistent outer
anchor. Require two groups for each retained edge. A missing edge splits the
output. A rearrangement is a discordant placement, with direction and cause
unresolved.

Test a held-out RNG stream (seed 20260520), 24 independent founders (eight
each with 8, 16, 24% substitution in distant taxa). For each founder test
intact, inserted, split-contig, inverted, duplicated and mixed half-donor
cases. Include reverse-strand windows and multiple samples in one group.
Report known bases, correct among known (including discordance with pivot),
and false junctions per intervention. Compare to ignoring anchor geometry
using the same raw center alignments. Report all simulations, do not tune
thresholds on them. A synthetic false junction or a real-call dependency on
a long target prevents use as polarizing evidence.
