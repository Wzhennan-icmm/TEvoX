# Supplemental family search, not a new test of threshold accuracy

The primary orthologously projected island screen found no repeat groups.
Generate candidate paired probes without requiring projected orthology,
to test for repeats outside that panel and then check any hits against
independent gap sites. Do not infer insertion homology from this selection.
Both genomes independently supply dense islands (same discovery criteria).
After the dual-family positional mask, use islands 100–500 bp, with
at least 40 distinct shared canonical 15-mers and a shared fraction of
at least 50% of the larger word set. Avoid reusing either probe and
keep at most 96 pairs by shared fraction and count, breaking ties by
coordinates. Keep original dispersed-copy filters. Cross-check source,
dispersed positions and partial consensus sequences against annotations
and the main gap probes only after discovery.
