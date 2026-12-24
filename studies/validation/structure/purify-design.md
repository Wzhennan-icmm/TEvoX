# alpha.20 decisions before examining the transcript search

Use the signed alpha.17 membership, raw3 library and original exclusions.
Keep all historical calls and do not infer a new character from a change
in rank. A host-like transcript is neither proof of ordinary genomic
sequence nor sufficient to exclude the entire family.

* Coordinates are zero-based half-open on the input reference. Mask only
  the overlapping segment if two different species support the same named
  host product in the same orientation, with ≥150 paired positions, ≥90
  paired coding bases, ≥85% identity each (at least one ≥93%), ≥2 exons
  and ≥1 supported splice junction per species. Require ≥120 bp joint
  span covering ≥70% of the shorter hit. Disallow low-quality, anonymous
  or transposition-associated products from automatic masking. Report
  single-species and unspliced coding similarity for review.
* Keep the unmodified FASTA intact. Encode quarantined coordinates as N in
  a derived library. Keep excluded references intact as competitors. Re-add
  the masked tracts as excluded decoys for command-line comparison. Split
  a touched signed cluster into singleton competitors rather than assuming
  continued equivalence after clipping. Do not let a removed competitor or
  boundary-crossing winner create positive evidence.
* Run the full old panels of 1811 genomic candidates, 504 nested strict
  candidates, 293 prior candidates, 12 recuts and 80 artificial truncations.
  Keep original panel sizes and use existing boundary audits. Treat
  R001713 as a known positive for host interference, not a held-out
  evaluation. Report what changed, including missing evidence. Require
  a non-excluded family and verified shared insertion plus independently
  located continuous outgroup joins at the SAME locus. Preserve prior
  geometry, ambiguity and upstream vetoes. No automatic change to trees.
