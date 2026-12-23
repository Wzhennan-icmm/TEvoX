# Additional assembly-wide seeding, separate from focal gap ascertainment

Before opening any repeat labels, enumerate dense tracts of canonical
15-mers with multiplicity 4–250 across droYak2. Use runs of at least
32 such words per sliding 64, allowing gaps up to 48 nt. Trim to qualifying
words. Require size 75–1,500 bp and at most 20% repetitive words in each
200 bp outer flank. Require a single primary droEre1 projection at
MAPQ 40–254 with 400 bases of context on both sides. Require at least
65% exact bases in the entire projection and 120 exact bases on each
200 bp flank. Require length difference ≤20%, nearest aligned exact
bases within 10 bp of boundaries. Reject overlap with known positions
of excluded families. If necessary cap the separate discovery screen
to the first 240 pairs ordered by decreasing number of dense words then
position. Run the same independent-copy screen as for the gap probes.
Do not add exploratory hits to the primary counts. Cross-check repeat
labels only after scoring. Search for event overlap with the gap screen.
