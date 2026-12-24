# Additional short-fragment check

Use all 17 fixed dm6 long alleles plus 200 nonoverlapping windows
on each side of the same length beginning 200 bp from each endpoint.
Keep only ACGT. Do not remove TE-like background. Compare to both
strands of the 5306-reference panel, separately scoring the excluded
references. Use ungapped segments >=16 bp with at most one mismatch.
Score length minus twice the mismatch count. One of the first two
8-mers always matches. Compare the maximum score to the corresponding
local maxima, counting ties against the motif and adding one to
numerator and denominator. Apply Bonferroni correction for 17 loci.
Require adjusted rank <=0.05, one best reference, no as-good excluded
match and independent lineage support on the same reference, same
strand with >=12 bp of reference overlap. This is an exploratory
local background check under approximate exchangeability. It does
not supersede the primary thresholds or establish TE identity.
