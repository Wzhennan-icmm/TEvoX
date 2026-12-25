# Family recovery and negative controls

Use the alpha.21 expanded 211–212 bp family. Discard flagged exon overlaps prior
to rebuilding one oriented consensus. Find the medoid among the modal-length
entries by Hamming distance within the modal length with deterministic ties, project a one-base
deletion onto it in each shorter copy, and take the column majority. Repeat
with each included copy omitted. Search the genomes in both orientations with
BLASTN word size 7, dust disabled and E≤0.01. Retain geometry and matching
positions rather than bases. Do not count two opposing local hits on a single
physical fragment as independent evidence. A full-body lead needs 80% query
coverage, ≥75% column identity, both arms ≥40 aligned positions and ≥30 matches
in the central 80 bp. A relaxed paired-fragment lead must share contig, strand,
order, with ≤10 bp overlap and ≤300 bp inter-fragment interval, ≥40 paired
columns per arm, central ≥20 matches and total ≥65% coverage. Require identity
≥70% on both arms. Controls remain separate. No tree calls from family matches.

## Follow-up, after the primary scan

Use the observed 11 yakuba review blocks and four provisional santomea blocks
for a sensitivity analysis. Choose a single representative per component,
preferring GCF, best aligned identities and then ID. Reproject to the same 212
seed-relative columns, recording indels separately. Call at least 75% column
agreement, including deletions, with a minimum of three samples. Report
leave-one-component-out distance to both profiles on jointly resolved
columns. This is descriptive, not a population diagnostic. Fixed differences
refer to this selected panel only. Preserve unresolved columns as unknown.
Re-search the raw assemblies of yakuba GCF, santomea, all three erecta,
orena and teissieri with the new santomea profile under the same thresholds
scaled by query length. Include terminal-preserving randomized cores in
a separate paired conditional check on real candidate regions.
