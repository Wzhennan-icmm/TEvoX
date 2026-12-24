# Frozen local graph design, alpha.21

Compare linear (pivot alone), near (all known short haplotypes) and graph
(also independently known intermediate bridge haplotypes). Build a layered
variation graph in cut-relative coordinates. Use the 64 bp on each side
as observed, without borrowing bases from other samples. Preserve the
colors of the complete path, so two half-donors cannot create a sequence
that was never observed. Search all offsets on both target strands, without
using the target center, anchor position or expected strand to maximize
the score. Use a 12/36/64 bp nested arm, weighting the three shells 4/2/1.
Require simultaneous support from both arms of a single donor path.
Count a match only at an observed unambiguous base. No indels or N in
the accepted 128 bp projection. No credit for hops over missing sequence.

Require at least 6 of the nearest 12, 17 of 36 and 62 weighted points
per arm, plus 13 of 24 and 39 of 72 overall. For the two graph modes
require another donor group supporting the same coordinate with 4 of 12,
14 of 36 each and 10 of 24, 32 of 72 overall. Require a 10 point margin
over any other peak outside ±3 or on the reverse strand, and 4 points
over distinct cuts within ±3. Require each independently optimized arm
peak within 3 bases of that same cut, with summed gain at most 20.
Low complexity and unresolved, non-local or non-returned anchors prevent
a confident call. Separate local transfer from full orthology evidence.
Require two independent external groups for a supported locus.

Use fixed seed 21921107 and a second independent stream 21921109.
Each stream has ten new ancestors per divergence stratum (16, 24, 32%).
Draw branch changes from a common ancestor through an intermediate node,
then sample a short pivot, a close pair in one group, an independent bridge,
two external groups and a technical duplicate. Use a random off-center
location for each target and do not supply true cut coordinates to the
scorer. Include paired intact, 48 bp insertion, N gap, tandem duplicate,
inversion, mixed flanks, displaced anchor, low-complexity and outside-core
short indel cases. Measure exact cut and locus recall among positives,
incorrect or false calls and missed calls separately. All runs are
diagnostic. Do not tune on the held-out stream, or the real fly study.
