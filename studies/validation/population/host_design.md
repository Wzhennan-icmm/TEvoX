# Long host-flank checks for polymorphic candidates

Keep F0023 (S033455), F0024, nearby F0022, and F0019 (S032538)
as a comparison. Source GCF_016746365.2. On both sides measure
three disjoint blocks ending at 1, 3 and 8 kb from the native cut
and both complete 8 kb arms. Independently place two allele windows
with 8 kb of host per side. Test both orientations against whole
assemblies, report competing hits including low MAPQ. Check source,
GCA_047112585.1, droYak2, santomea, teissieri, orena, both major erecta
assemblies, droEre1, dm6, droSim1 and droSec1. No votes for other
assemblies of the same species.

A host segment is an anchor at >=70% paired query bases, >=75% identity,
MAPQ >=30, no second comparable placement even with lower MAPQ. Test
coherent order of the anchors on the interval containing the candidate.
Require both 8 kb arms to reach the assembled center and independent
distal anchors per side to consider rescue of ambiguous proximal arms
in otherwise coherent alleles. Project both target words around the
two cuts of the long allele or the single word at the short junction,
requiring ungapped coverage of the nearest 12 bases in both directions.
Flag unclear target word, repeat, additional sequence, incomplete or
conflicting arms. Audit the return locations of candidate flanks to
source. Inspect missing sequence separately from structural change.
Short states in a different assembly do not resolve population
frequencies or establish insertion polarity.

## Additional diagnostics after the 8 kb maps

The droYak2 primary path has a short junction for F0023 and F0024.
Both loci have segment matches on chr3R_random. Check whether those
secondary matches encounter ambiguous sequence before traversing both
host arms. Extend farther to disjoint 8–16 and 16–32 kb tiles and keep
the longer measurements separate from the primary audit. Use the
droYak2 primary path differences from GCF on each side between 30 bp
and 2 kb for a retrospective mismatch comparison on the archived reads.
Require a contiguous 7-base alignment window around isolated mismatches
between the two assemblies, and no gap in a 3-base window on the read.
Compare mismatch fractions against contiguous assembly-matched sites on
the same side to control for read-specific error; permute read-group
labels within each locus. Mismatches alone cannot confirm alternate bases.
