# Conditional repeat audit · design before alpha.18 scans

Use the existing joint search as the first hurdle. Never promote a result that
failed the existing competition, coverage, entropy, audit or exclusion filters.
An unaudited statistical lead remains unaudited. A reference marked unknown
does not count as a resolved source. Keep the number of loci in the complete
original panel for both the dinucleotide and repeat-format tests.

For each period k from one through min(12, floor(n/3)), move intact profile
columns among positions with the same residue modulo k. This keeps each
phase's base preferences, missingness and joint scores, including ties between
species. The null at k is independent exchangeability within phases, conditional
on the observed joint column multisets. Search all nonquarantined references
on both strands on every draw. Compare the maximum score to the original
maximum. Ties are adverse. Use a fixed cap min(65535,max(1023,32*N−1)), stop
on first exceedance, and use the sequential Monte Carlo rank 1/t (or 1/(cap+1)
with no exceedance). Reject a repeat-compatible explanation only if *every*
period passes Bonferroni at 0.05/N. This is an intersection-union test:
the largest P is required, not the most favorable P over the period scan.
A single failing period permits stopping. A conditional orbit of fewer than
20*N different score matrices or a cap below 20*N−1 cannot support a call.
No independence of tests across periods, species, or reference records is
assumed. Trial seeds depend only on the locus identifier and the period.

Separately record short-lag concordance in each group and on the matched
reference segment. Flag a period with at least three complete units, shifted
identity at least 0.65 and excess over random composition at least 0.25.
The raw-risk rule requires two carrier groups or one carrier and the reference
at a common period. These flags are annotations, not P values. A flagged
residual after conditional testing still requires review for repeat structure.

Benchmark frozen alpha.17 panels and an independent deterministic synthetic
stress test. Generate homologous fragments that drift from a reference and
then separately in each group. Include reverse hits, simple random sequence,
independent tandem sequence, and tandem decoys that share only repeat grammar
with a tract in a reference. Synthetic labels test statistical triage only,
not insertion polarity or historical TE provenance.

## Follow-up specified after the pilot and before the separate holdout

The pilot exposed two false leads at 24 bp with 9 and 10 bp periodicity.
The original three-unit rule could not test these. Keep the three-unit test
unchanged. Add a separately reported abstention for a shared unsupported
period with *two* units and ≥12 shifted comparisons. Require the same raw
concordance and composition excess as above. This guard can only consume
leads. Report the three-unit decision and the guarded decision on both sets.
The pilot is a development set for this guard, not an independent validation.

Use a new seed 180553 and 256 holdout pairs, 32 per stratum, lengths
22/27/33/39 bp, 60% AT, units 3–12 bp. Include an indel in one species
in one quarter of the ordinary TE pairs. Add a true repetitive TE stratum
and a second shared-tract decoy stratum at 10% divergence. Use the same
phase model and calibration. Do not tune parameters after this holdout.
