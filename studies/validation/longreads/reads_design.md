# Raw-read audit, 0.5.0-alpha.22

Use the same BioSamples as the GCF yakuba and erecta assemblies and
GCA santomea reference. Before counting any read support, fix the first
653,928 SRA spots of SRR12277927 and SRR12282725 (four RS II cell
equivalents each) and the complete SRR10523781 Sequel run (328,038 spots).
Keep the two kinds of evidence separate. Clip RS II data to the archive's
HQ interval. Use host sequences, never core similarity, for read selection.
Use two non-overlapping exact 15-mers on each flank, outside the inner
24 bases, from the same spot. Competition is against the complete native
genome, with secondary alignments. Use a single primary contiguous alignment,
MAPQ >=30, >=1 kb aligned span, >=70% matching columns, >=300 mapped
bases in each outer 400 and >=60 matches on each proximal 100. Require
anchors at the event boundaries or within 8 bp, and estimate the read
distance between the two aligned host endpoints. A long call requires
distance within 20% of the expected length and >=65% matched bases
across the assembled insert. A short call requires a distance within
25 bp of zero, allowing PacBio noise. A length disagreement outside these
bounds must not be reclassified as the opposite allele without checking
its sequence. Report counts by spot, conservatively collapse reused hole
numbers and near-identical alignment endpoints. Require three concordant
representatives, both directions and no opposing spans for replicated
support. Do not infer an allele from missing reads. No species-level
phylogenetic calls from reads alone.
