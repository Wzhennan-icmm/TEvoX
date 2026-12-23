# Frozen simulation design for ancestral-flank projection

Use panels A through D for development and descriptive comparisons only.
Panel E uses the complete alpha.13 C distribution with a fresh seed,
7712567, chosen before generation. Its independently generated 288
loci include 144 positives at target Z, of which 72 are distant (tiers
3 and 4), and 144 negatives, including assembly breaks, duplicate or
opposing placements, gaps, replaced cores and one-sided matches.
Follow the [alpha.13 design](../multihop/blind-design.md) including
all lengths and strand classes. M,N,P are pre-specified first-leg
observations, a random zero to three per locus. Accept U and V only
from the existing two-stage procedure. Do not supply the true latent
ancestral states, ancestral sequences, Z alleles, or target labels to
any inference command.

Freeze prediction code and parameters before inspecting E performance.
Compare with the prior default two-stage procedure at Z on the same
ordered input. Include every locus even when no intermediate is mapped.
Also report the previous supplemental disjoint-route check as a separate
sensitivity analysis. Keep supplemental candidates distinct from default
endpoints. Do not pool test and development results.

Score correct only when contig, strand and state match and each endpoint
is within 5 bases. An incorrect call on a positive incurs both an error
and a lost true positive. Use original scorer and matched resampling of
whole loci (2,000 draws, seed 41, percentile interval 2.5–97.5%). Report
correct, exact, accepted negatives, erroneous J calls, precision, recall,
F1, paired differences and distant stratum. Record gains and losses,
including individual misplacements. Compare performance to a single
donor or extant-allele control where available. Interpret gains as
projection gains, not proof of a true restored ancestral sequence.

For each reconstructed inner root, replay the simulation to recover its
hidden bases in the coordinates of template A. Apply the exact original
terminal indel edits to both tracks, marking insertions into A as
unscorable, and check the assembly hashes and template flanks. Compare
identity against using A itself at the same scorable A columns. Count
N or other ambiguous predictions as missed bases in the full-coverage
comparison and report their fraction and called-only identity separately.
Disclose how many loci supplied inner roots. Omit the outer composite,
which does not correspond to a single simulated node. This measure is a
base-level diagnostic under the simulated process and cannot establish
the correctness of an inferred sequence in real species.

As a matched ablation, submit the pivot sequence instead of each
ancestor's lateral sequence (A for the inner root and the lexicographically
first accepted outer pivot at that locus for the external model). Keep
native probes, eligibility, putative allele bodies and all scoring and
validation settings unchanged. This tests the impact of the reconstructed
flank including its uncertainty masks. Run both arms before scoring E.
