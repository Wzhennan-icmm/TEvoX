# Paired interrupted fragment search

Freeze before scoring. Use BLASTN 2.16.0 blastn, word 7, DUST, match
1, mismatch −1, gaps 3/2, E ≤ 10. Treat the two carrier queries as
correlated. Never add bits between genomes. Check individual contiguous
hits and collinear pairs of separated HSPs. Each HSP needs ≥27 bits,
≥24 bp on each sequence and at least 4 bits of 3-mer entropy on both
for a positive lead. A carrier needs ≥40% query coverage, ≥40 aligned
query bases and ≥47 bits. Allow up to 8 bp terminal HSP overlap,
charge two bits per reused base and an 18-bit search penalty for two
gaps of ≤512 bp. At least one gap must be ≥16 bp. Both carriers must
agree on the same reference intervals (≥60% of longer span and ≥18 bp
per part) and split geometry (gap difference ≤12 bp or 20%). A passing
blocked reference in either carrier, even low complexity, vetoes the
locus. Use the alpha.10 blocked list, both families and historical
sequence controls included. Keep hits for review only.

Compare alpha.10 and these single and combined paths on archived
positive, shuffled, separate-ends, old and replica panels. Inspect P09,
P10 individually. Record exact source among leads and best assignment
separately. Add 144 simulated interrupted positives and 144 negative
pairs from the same library (unrelated second intervals, reversed
order or incompatible spacing). Compare to the unmodified alpha.10
tool. Do not adjust the rules after scoring. Report failures and
ambiguous references. This is a test with sources in the library,
not a measure of TE insertion accuracy or a polarized character.
