# Exploratory enrichment for independent families

A high shared 15-mer fraction between two genomes may simply select a
conserved gene. Independently index all eligible 80–1,500 bp dense islands
within each genome. Retain probes with at least two matches in disjoint
host contexts separated by >50 kb in each genome, using at least 18
distinct shared 15-mers and coverage ≥20% of the larger distinct word set
as a computational prefilter. Pair across species by the same 15-mer rule,
then order by lower assembly-specific abundance, shared fraction, and
coordinate. Prefer context-diverse pairs; do not reuse probes. Limit to
96. Subject all proposals to the original BLAST, host and family filters.
The computational prefilter overlaps the eventual evidence. The screen is
exploratory and cannot establish accuracy, orthology, or TE insertions.
