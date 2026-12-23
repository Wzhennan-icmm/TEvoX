# Design for bridge projection and local synteny, alpha.12

Start from alpha.11, including known errors and incomplete calls in this fly
panel. No reference topology, tree scores or expected target states enter
alignment, thresholds or the decision to accept a locus.

* Input to the fly study is the 1,733 short and 17 long indels. Use the
  unmodified historical direct EQX alignments for ananassae (k15 and k11)
  and elegans (k15). Map the 763 previously accepted, reciprocally
  supported intermediate alleles from five other outgroups to both
  targets using k11. Collapse biarmipes and suzukii for sampling. No
  path through one of the distant targets is allowed. A bridge supplies
  a query, never its state as a prediction. Re-read both target boundaries.
* Compare the original locator with the same direct input, a new
  direct-only local-synteny analysis, a bridge-only diagnostic and the
  combined method. Require multiple genomes with unambiguous locations,
  a matching allele template, and ordered, correctly oriented anchor
  windows on **both** sides. Check competition, conflicting alleles and
  nearby annotated TEs. Keep uncallable and discordant cases unknown.
  Record both path support and the underlying ingroup IDs. Distinguish
  new positions from shifts and losses. Different seed runs have no
  independent weight.
* Compare returned flanks in the original coordinate systems, retain all
  conflicts and separately check the intermediate genomes. This is a
  consistency measure. It cannot measure true recall on the flies.
  Do not count a dependent intermediate and the bridged call as two
  independent polarizing votes. Assess the original branch only after
  localization. Analyze TE-only data separately.
* Use a pilot simulation A for development. Freeze the decision code
  before predicting either of the new evaluation sets B and C. Report
  absolute changes in recall and false calls on **all** loci, including
  where no bridge was observed. Compare precision and false J calls,
  including high divergence. Do not replace the default locator.
