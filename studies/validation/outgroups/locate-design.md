# Outgroup localization design, alpha.11

Fixed before fitting the trees, evaluating blind calls or counting new calls.
Input consists of one pre-oriented query per source genome and locus, with
equal flanks around a long allele F or a joined cut J. Both states must be
represented among the queries. Use all alpha.10 k15 files and the additional
k11 file where available. Multiple seed runs do not create new source genomes.
Use the original annotation guard ±20 bp for droAna2.

1. Trace an EQX alignment across both boundaries. Require MAPQ 40–254
   and primary status, spanning at least 120 bp on both sides. Require
   ≥39/64 exact matches in each inner flank and ≥55% matches in the
   next 56–96 aligned query bases on each side. Do not use alignments
   broken at the junction.
2. Estimate the cut on each side via median offsets of exact matches in
   bases 5–20 from the boundary. Require ≥7 such matches on each side
   and ≥75% within 2 bp of the median. Reject a source with competing
   placements, including plausible secondary crossings and disagreement
   between seed runs. No mapping implies no observation.
3. A J call requires absolute residual length ≤2 bp. An F call requires
   length within max(2 bp, 20%) of the median long length. In a native
   long template require ≥65% exact and ≥80% paired body bases. In a
   native J template require no local gap >3 bp within 8 bases of the
   junction. Require a matching native template among the contributors
   and ≥2 distinct agreeing source genomes. Reject a locus on discordant
   states, ambiguous geometry among qualifying spans, inconsistent
   strand, contig or either boundary spread >8 bp. Report midpoint
   coordinates for J and median endpoints for F.
4. Compare both old rules, both seed settings for the original distant
   outgroup, and report source composition. A k-mer sensitivity run and
   the main result cannot be considered independent. No inference may
   use the expected clade, species names, or reference outgroup states.
