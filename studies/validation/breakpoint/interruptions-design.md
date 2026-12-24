# Exploratory matched-repeat experiment

After observing the loss of all 32 repetitive positives in the phase-filter
holdout, examine a separate, non-promoting diagnostic. Do not change the
frozen filter. Evaluate the best local aligned reference segment (≤63 bp)
against the aligned carrier groups. Infer the shortest plausible period
from the reference alone, with at least three units and the existing
0.65 agreement and 0.25 excess rules. Within each phase with a strict
reference majority, count off-majority bases supported at that exact
position by the reference and at least two unanimous called carrier groups.
Compare this count to its exact conditional distribution under independent
permutations of joint carrier columns within each phase. Report at least
two shared interruptions and a conditional upper tail ≤0.05 as a follow-up
priority only. Library selection, partial alignment and period uncertainty
preclude a calibrated discovery P value in the candidate data.

Independent benchmark with seed 180654. 512 pairs with a prespecified
reference, 128 per length (24/32/40/56 bp). Draw a common 3–12 bp motif
with 60% AT background. Independently vary its repeated copies twice at
8% or 16%. The positive pair descends from the first varied copy, the
negative pair from the second. Use the first copy as reference for both.
Both have 4% further shared and 4% species-specific changes. Match the
two classes for length, motif and marginal divergence from the motif.
Include unresolved periods in the denominator. Also report a sensitivity
check with the true simulated period. These are fixed aligned references.
Run the same inferred-period diagnostic on selected real and previously
tested synthetic hits, with no upgrades or post hoc threshold changes.
