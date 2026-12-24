# alpha.21 copy search design

Predefine search on paired G nominations (1,811), old yakuba and erecta U
assemblies (270), the untrimmed bodies of 80 R controls and one dm6 POGON1
structural control. Recover both oriented carriers and their 120 bp flanks.
Search both strands of both GCA and both GCF Drosophila assemblies plus dm6.
Accept an exact informative 12-mer (≥3 letters and no single base more
than 9 times), ≥80% identity across the entire ungapped body of either
carrier, and 120 bp of context on both sides. N is not a match. Keep
one best hit per overlapping site. Retain at most the 32 strongest
per locus per assembly; record overflow. Mark saturated searches and
ambiguous contexts as unsafe. Measure independently of candidate TE
class. Never infer transposition from frequency alone.

Connect same-contig candidates within 50 kb or candidates with an
informative shared 15-mer on each host flank, including carriers.
Count a connected component once. Coordinates are zero-based, half open.
Flag overlapping exons, prior host and splice conflicts, masked reference
competition, excluded reference detections and overlapping TE annotations.
Use only the first two separated annotated 186 bp dm6 POGON1 copies as
positive query arms. They are independent pieces from one species, not
evidence for the target clade. Full-length coverage refers to the
query, not to an experimentally verified autonomous-element boundary.

Also include a fragmentary dm6 Transib-N1_DM challenge (the two longest
annotated fragments on different chromosome arms) to examine how strict
boundaries affect known labels. No assumption of complete termini.
