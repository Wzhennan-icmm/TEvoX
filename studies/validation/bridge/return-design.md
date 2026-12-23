# Distal return checks for bridge projections

Frozen before observing alpha.12 calls. Reuse the alpha.11 ingroup allele
coordinates, the declared intermediate coordinates and both target
assemblies (droAna2, elegans). No reference tree or allele truth is used.
Check all accepted calls from the main method, ablations and the alpha.11
distal subset. Retain failures and conflicting projections. Count a site
once per target and method. A call differing in state, contig, strand or
either endpoint by >8 bp relative to an alpha.11 accepted forward call
cannot replace the old call. Give its return status separately.

1. Return the two 4 kb segments 1.4–5.4 kb outside the left and right
   boundaries, disjoint from the 1.2 kb forward queries. Reuse the exact
   alpha.11 minimap2 parameters and tevox_reciprocal.anchor. Recover
   original evidence where the same query already exists. First audit
   the declared ingroup sources. For comparison between methods also
   test **every observed ingroup source** for the locus, irrespective
   of the forward path. At least two sources must return on both sides,
   and no clear conflict is allowed. Separate ambiguous/unmapped from
   conflict. Never add a bridge vote to meet the ingroup requirement.
2. Also return both segments to the actual intermediates. Require at
   least one bilateral intermediate return and no conflict if a bridge
   participated in a new supported call. This is a path sensitivity
   check. The intermediate and the ingroup are correlated.
3. As a stricter diagnostic, split each flank into two fixed 2 kb
   intervals. Inspect each EQX alignment in oriented query coordinates,
   requiring ≥200 columns at ≥60% matches per interval and MAPQ 30–254
   on the best segment. An alternative with ≥85% of its matches on
   another contig, orientation, or with >1 kb difference in projected
   boundary makes that interval ambiguous. Also audit nearby competitors
   ignored by the original full-side test. Require correct side, order
   and orientation, and ≤1 kb absolute median exact-match displacement.
   Report three-of-four and four-of-four returns per source, always on
   both sides, with any clear conflict vetoing the chain. Counts from
   halves of the same HSP describe geometric consistency only. They are
   neither additional independent observations nor short-allele truth.
4. Recompute target-level overlap, additions, losses and disagreements
   under each tier. Keep alpha.11 versus each method separate. Confirm
   identical placements and original return results against alpha.11's
   archived PAFs. Never use reverse neighborhood compatibility as proof
   that the reported allele is correct.
