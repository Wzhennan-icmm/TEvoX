# Independent annotation-led search

Use all UCSC RepeatMasker BED features from droYak2 and droEre1, including
the two excluded classes as diagnostics. Screen individual features,
coalesced islands and interrupted same-family chains. Do not nominate
sites by prior IDs. Search both strands of each whole genome using unique
14-mers independently on each side of each interval, without requiring
a preexisting whole-genome alignment. Reject competing arms and pairs
landing on different sequences or strands. Keep intermediate gap sizes
for auditing. A joined near comparator is insufficient by itself.

For manual review require concordant paired carriers, reprojected joins
in at least two of dm6, droSec1, droSim1, projection back to the original
locus, concordant homologous sequence in the two carriers, no historical
sequence or annotation veto, and two independent external groups.
Adjacent or overlapping starts cannot confer replication. Nonmatching
arms or missing sequence are unknown. The primary negative result is
reported before attempting exploratory reclassification of any borderline
cases. Search each genome once per pass, including small and unplaced
scaffolds. Test joined, retained, reverse, duplicated and missing arms.
