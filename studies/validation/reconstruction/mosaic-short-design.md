# Diagnostic for fragments shorter than the BLASTN review threshold

The 17 S markers have melanogaster bodies of 16–41 bp. Predeclare an
additional descriptive scan for them and the 270 long leads plus U000885.
Do not change primary criteria. Search all called 14-mers in each native
and reconstructed body against the same 199,433 historical annotations
used by library_segments.py in both directions. Require trinucleotide
entropy ≥3.0 in the seed. Keep the longest exact match extended from
such a seed per query and annotated copy. Use four additional queries
per joint probe with bases shuffled independently within called runs
(seed 809, no change in masked columns). Exclude host neighbourhoods
±50 kb, discard flagged families and report lengths 14,16,18,20.
For a descriptive lead require that the joint sequence and two lineages
have matches to the same allowed label, each with at least two copies
on different scaffold records or >50 kb apart. Different labels and
sequences can supply the best match for different queries. These hits
have no element-coordinate or independent family confirmation and cannot
promote a locus or contribute to phylogenetic support.
