# Fixed criteria for query-seeded, library-free repeat discovery

Treat two allele bodies as probes, leaving TE labels and tree topology out of
discovery. For the fly screen, search both old source assemblies independently
with BLASTN (9-mer seed, DUST on, E ≤ 1e-6). Require each probe to align at
≥60 bits, ≥75% identity, ≥45 nt, ≥60% query span and aligned trimer entropy ≥4
bits in both query and target, to the same genomic interval (reciprocal
overlap ≥70%). Exclude carrier loci and their ±50 kb neighborhoods.
Do not count positions within 50 kb as distinct. Reject low-complexity
hosts, short contig edges, local arrays and paralogous flanks. Require at
least two dispersed additional positions **within each assembly**. Never sum
across species or call the assemblies independent evidence of transposition.
Collapse loci that reuse dispersed hits into conservative review groups.
Reject either excluded family by historical control homology before admitting
a lead and mask their known positions. Require distinct junction contexts
and report any consistent terminal duplications separately. Even a repeat
with terminal evidence remains a lead until TE origin, host orthology,
independent assemblies, absence and ancestral polarity are established.

Compare with simulated dispersed, decoy, tandem, shared-host, short, low
complexity, and excluded controls plus shuffled probes. Historical 134 and
fresh gap nominations are separate panels. Keep all thresholds fixed on
real data. Input hashes, counts, and observed limitations will be reported.

Host checks on 256 bp on each side require all bases called and trimer
entropy at least 4. Reject a copy sharing ≥8 distinct canonical 9-mers
on either flank with a source or previously selected copy in the
same assembly. Reject non-overlapping paired hits within 2 kb of each
other as potential arrays. Saturated pools (>256 distinct candidate
positions within one assembly, or >1,024 filtered HSPs per probe)
cannot pass. Require both probes to also span both original sites on
one consistent relative orientation. A possible duplication is reported
only at exact, mutually concordant boundaries of full-length hits, for
matching non-simple 5–12 nt immediately outside. Inspect exact
length agreement in both assemblies without using it to rescue a failed
candidate. A historical region match of ≥85% identity over ≥70% query
at E≤1e-8, or any overlap with a known same-family interval, bars that
site. Use no family annotation for promotion.
