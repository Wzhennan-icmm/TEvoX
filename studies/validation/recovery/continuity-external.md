# Additional empirical transfer, before running

Reuse existing dm6 → droAna2, droSim1 and droSec1 genome-wide minimap2 PAFs.
This validation was added after the frozen primary analysis. Use no changes to
the rules. Exclude ±500 kb around the MARINA focus. Require one primary MAPQ
40..254 mapping for each genome, with ≥300 bp alignment on either side and
±8 bp continuously aligned (matches or substitutions) at the site. Sample on a
19 bp grid in dm6, with ≥100 kb separation within chromosome and no ambiguous
bases. Draw up to 12 sites on each of chr2L, chr2R, chr3L and chr3R by stable
hash ordering, first from sites with 40..51 exact matches in a gap-free 72 bp
query span against droAna2, then up to 12 per arm without this filter. Do not
reuse sites. Give all methods 480 bp windows with a varying internal cut in
droAna2, and the same targets interrupted with 48 bp local sequence from
outside each window. Keep each cohort as one panel, with 999 shuffles for at
most 48 windows. Report scoreable cases, exact and ±2 bp against CIGAR, and
false reviews. This measures transfer in long PAF blocks only. The CIGAR
proxy and sequence-based cut prediction are correlated.
