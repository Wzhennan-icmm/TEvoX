# Post-selection reciprocal test

After inspection of the extended, shared terminal words and local scores,
retain the two bases presumed to represent one target duplication. Report
this sensitivity analysis separately from the nominal and extended cuts.
Use a query spanning 1,500 bp either side of each projected deletion
junction, after keeping the two bases. Search whole assemblies with
minimap2. Check both 1,500 bp target arms separately back in yakuba.
Require a unique alignment with MAPQ ≥30, 500 or more paired columns
and ≥75% identity over the aligned span. Require agreement in contig
and orientation, exact transfer of the virtual cut with 12 continuous
columns per side, ≥30 identical positions in each of the nearest 48,
and the two identical central bases. Test the same proximal requirements
for each returned arm on its own side. Allow at most four unprojected
bases and 8 bp deviation at either returned end. Keep local, forward,
and reciprocal checks separate. No automatic tree calls. This test is
exploratory, uses the same genomic data and targets a possible empty
allele in erecta, which would not support the proposed shared insertion.

The original asm20 run clipped one or both proximal returns. Keep its
outcome and separately try a denser minimizer index with less costly
substitutions. Finally, as an exploratory test, project the proximal
600 bases of each arm end to end, with free unused reference ends and
without fixing the cut. Restrict each search to ±600 bp of the endpoint
extrapolated from that arm's own unique genome hit (no nominal yakuba
endpoint is used for the search). Score +2, -3, -4 for matches,
mismatches and indel bases. Require one best endpoint, at least 12 points
over alternatives more than 8 bp away, at least 75% matching columns and
30/48 proximal matches, and continuous projection of the terminal 12 bp.
Only then compare with the expected coordinate, keeping an 8 bp tolerance.
Retain the forward span and exact shared word criteria. No substitution of
an unanchored local optimum for a missing global hit.
