# Joint fragment test, alpha.15

Before locus scoring fix the following procedure. A match is review evidence for
an ancestral fragment, never evidence that the short allele carries a TE.

* Use the previous 17 derived-short markers, 270 long-allele candidates,
  U000885 (single comparator), ten long split leads and 134 old controls,
  without summing overlapping panels. Include only previously placed long
  alleles in reconstruction, plus verified long relatives and distant calls on
  the primary assembly. Use the short states as direction checks only.
  Count yakuba, santomea, teissieri as one lineage and erecta, orena as one.
  Group biarmipes with suzukii and melanogaster with simulans and sechellia.
* Align each oriented fragment to the longest leaf with affine gaps.
  Vote once per lineage, masking ties. Use 60% majority and at least two
  lineages for a secure base. A sole remaining lineage may fill missing
  sequence, never count as secure. Omit insertion columns unless aligned
  without length ambiguity. Record the support map. Never fill from a TE library.
* Screen consensus and observed queries with BLASTN using a seven-base
  word, +1/−1, gap 3/2, DUST off. Use both the 5126 species-specific records
  and the 180 curated fly references. Veto any flagged family, including
  the prior 116 records and historical exclusion sequences, matching the
  core at E ≤ 1e-5 (at least 24 bp). Track context separately by searching
  the carrier sequence plus 120 bp both sides against the full library.
* Review requires reconstructed HSP E ≤ 1e-7, identity ≥70%, ≥32 query
  bases, ≥40% coverage, ≥24 secure aligned bases and query and target
  trinucleotide entropy ≥3.7. Require two lineage-specific native hits
  (E ≤ 0.05, ≥22 bp, identity ≥65%), same strand and element segment,
  ≥18 collinear aligned bases within 5 bp per native hit. Reject references
  within 8 bits of the top score, opposite orientations or distinct competing
  reference intervals within that margin. A continuation ≥25 bp beyond an
  edge in any source at E ≤ 1e-7, covering ≥half of the insert or ≥40 bp of
  it, restricts interpretation to context. Count unsupported short hits
  separately. No positive by pooling several weak family labels.
* Use a fixed random seed (481936) for synthetic 160 bp ancestors with
  15%, 25%, 35% shared substitutions, eight descendants in four groups,
  independent substitutions and small deletions. Use 24 loci per tier.
  Compare group-confirmed reconstruction against two group-specific
  strong native hits without reconstruction. Controls include unrelated
  background, excluded families, one-lineage copies, host extensions,
  competing references and very short fragments. Use the real TE library
  as background. Score only the exact synthetic source.

Implementation note before scoring. The shared relic parser defines
entropy as zero when any N occurs. Here N represents explicitly masked
columns, hence count trinucleotides only in observed ACGT runs (exclude
all windows touching an N, never splice the flanking runs). BLAST and
the secure-base requirement still include the ambiguity penalty.
