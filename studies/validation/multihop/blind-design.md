# Frozen simulation design for successive intermediate references

This plan precedes simulation and prediction. Test actual minimap2
alignments, never a table of simulated hit scores. No expected tree,
expected locus, state or simulation label enters the prediction commands.
Use panel A for development only and make B and C predictions with fixed
rules before reading their scores. Fixed seeds A 837209, B 1753381, C
6235579. The arbitrary letters below label simulated genomes, not species.

* Original sample A–D contains two F and two J alleles per locus. Preexisting
  intermediate placements M, N and P are provided at 0, 1, 2 or 3 genomes
  per locus. Each observed intermediate traces back to all four original
  templates. Two new samples U and V form one stage. Z is the focal last
  stage. Each intermediate forms its own group. The new stages must be
  located from scratch. Alleles on intermediates are independent of the
  final target. A first-leg placement here is given, not independently
  rediscovered. Include a subset with no such placement.
* Model successive shared branches toward (M,N,P), (U,V) and Z. At the
  four divergence tiers use per-branch substitution probabilities
  (6,8,8), (10,10,11), (13,13,13), (15,16,16) percent in A/B.
  In C use (8,8,9), (11,12,12), (14,14,14), (16,17,17) percent.
  Correct for possible reversions when interpreting these probabilities.
  Independent terminal variants in originals, M/N/P and U/V,
  short conserved stretches, low-rate small flank indels, and varying
  GC further change observed distances. The highest two tiers constitute
  the distant stratum. Outer returns use sequence beyond 1.4 kb and through
  5.4 kb, with branch rates scaled by 0.55 in A/B and 0.70 in C.
* A has 96 loci, B and C 288 each. Balance final target validity, F/J,
  strand, divergence tier and lengths 10–19, 20–49, 50–130 bp.
  Half the final loci are negative. Randomly make a quarter of U and
  V placements negative, independently of Z, including some failure of
  both. Negative placements include competing copies, complete or
  one-sided absence of corresponding outer flanks, decoy windows,
  assembly breaks, masked N and inconsistent central lengths. Some
  valid loci have nearby indels or local competing copies. Report every
  valid and invalid target, including cases lacking earlier placements.
* Run original queries with k15/w9 and k11/w5 and intermediate queries
  with k11/w5. All methods use the same template and central ±1200 bp
  setup as alpha.12. Compare alpha.12 tevox-bridge with tevox-bridge-check
  at its default bilateral return setting to alpha.13 with U,V then Z.
  Also verify the alpha.13 one-stage Z result on the same direct inputs.
  If these baselines differ report them separately. All calls require
  original-source returns. The two-stage route must verify its preceding
  intermediate evidence. Count errors separately for U, V and Z.
* Require the correct target contig, strand, state, and both coordinates
  within 5 bp. Every wrong accepted call counts as a false positive
  and an incorrectly placed positive also loses a true positive. Report
  exact coordinates, precision, recall, F1, negative calls and erroneous
  junction calls. Compare the two methods at Z by gain, loss, and
  percentage-point differences. Bootstrap whole loci with identical
  draws for paired methods (2,000 draws, seed 41, 2.5% and 97.5%
  percentiles). Report the distant stratum and availability of first-leg
  templates. A change in confirmed negatives or in error counts must
  accompany any claim of increased sensitivity. No pooling of panels.
