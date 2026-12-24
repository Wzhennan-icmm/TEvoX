# Masked natural copy experiment, planned before extraction

Use the six fly assemblies from the alpha.18 dispersal test. Within each
assembly and TE label, require at least six non-overlapping annotations
of ≥400 bp with ACGT and usable unannotated host flanks. Remove excluded
families, close neighbors (50 kb) and copies sharing flanking 15-mers on
both sides. Work within assembly to avoid counting orthologous alleles as
independent genomic loci. Families and assemblies can still be correlated.

Use the longest remaining copy only to propose a 48 bp tract with a
descriptive lag (identity ≥0.65 and composition excess ≥0.25 at 1–12 bp).
Scan every six bases, flanked by 60 bp on each side within that copy.
Require unambiguous independent placement from flanks, masking the
48 bp tract, using at least one exact 10-mer on each side at the same
offset, ≥75% identity on each 60 bp arm, unique best placement. Keep
only candidates with at least five other placements. Choose one per
assembly/label by descending number of placements, then shifted agreement
then lowest offset. Select carriers as the first two by stable SHA256 of
annotation identifier. Other copies become donors. The pilot itself does
not vote. No tuning on retrieval. Negative controls rotate the pair
jointly within each inferred pilot phase by an independently sampled
permutation, with 8 paired decoys per case. Use the same fixed algorithm.
The label is an annotation proxy. This benchmark measures targeted
retrieval conditional on placement and selection of repeat-rich regions,
not confirmation of a tree character or a population-level false call rate.
