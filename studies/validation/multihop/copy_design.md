# Frozen reciprocal copy check

Screen all 289 alpha.12 loci with permitted shared library references against
two newer assemblies per species, including all 24 prior host-flank leads.
Report each stratum and all failures. Compare raw and deduplicated calls
against the 24-site short-flank remapping exercise, without treating an
old call as truth. Inputs already selected for the focal species cannot
estimate unbiased accuracy or support tree reconstruction.

For each source side align independent 1,200 bp tiles at distances
0, 1,500, 4,000, 8,000, 14,000, and 22,000 from the boundary without
using the body. Reject gaps on the path and require ≥80% tile coverage,
≥90% identity, and ≤8 bp clipping at the inner edge of the first tile.
Enumerate primary and alternative hits before deciding. Count a distal
anchor only with conserved orientation, order and position (error at
most 100 bp plus 2% of separation). Require at least two compatible
distal tiles on each side, including at least one unique high-confidence
one (primary MAPQ 30–254 and no distinct alternative at ≥95% matched
bases). Opposing unique anchors, capped near-hit lists or several
supported placements beyond 10 bp veto the side. Near matches must
score at least 90% of the best, independently on both sides. Require
both sides to give a collinear interval. Test body conservation only
after choosing the host, by the established tevox-remap length
(80–120%) and global identity (≥80%) criteria. Reverse the procedure
and require a round trip within 10 bp. Flag duplicate intervals and
many-to-one projections, and count distinct placements separately.

Only dual annotated loci with host flanks already checked in both
species and consistent placement in both newer assemblies of each
species could be prioritized for a new insertion search. A pass through
this assay establishes neither orthology between species nor an empty
outgroup. Keep single labels as diagnostics. No unsourced indel can be
admitted. Check synthetic tandem, competitor, broken synteny, reverse
orientation, gaps and collisions before interpreting results.
