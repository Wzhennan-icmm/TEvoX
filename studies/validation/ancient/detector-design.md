# Paired ancient-fragment screen, alpha.10

Design fixed before running the detector or generating benchmark sequences.
This screen is for short unambiguous fragments. Output is a lead for review.
It cannot validate a TE family, a nonlocal copy or the polarity of an indel.

* Search both strands of both carriers independently against the nine
  alpha.9 TE libraries (all 5,126 records). Index spaced words at positions
  0,1,2,4,7,9,10. Skip words occurring >8,192 times in the library. Rank each reference by its largest cluster of at least
  two hits within four diagonals. Per strand, refine the strongest window
  (40 bp extra on each side) in each of the top 32 records. This heuristic
  can miss weak hits and multiple domains.
* Score the best local gapped path in bits relative to an add-one-smoothed
  first-order Markov model fitted to that query strand. Match probability
  0.72, equiprobable substitutions, gap opening probability 0.015 each way,
  gap extension probability 0.4, background insertions. For **each** carrier
  require score ≥ log2(2 × library bases × total queried bases / 0.05),
  a search-size penalty for both orientations, every position and all queries
  in the run. Do not multiply carrier probabilities. This plug-in heuristic
  is not a calibrated p-value or a guarantee on the error rate.
* Require ≥40 aligned query bases spanning ≥40% of the query and 3-mer
  entropy ≥4 bits within both aligned fragments. Both must align to the
  same reference with intersection ≥60% of the longer reference span.
  A qualifying excluded reference vetoes the pair. Exclusions include
  alpha.9 blocked aliases and direct strong matches to the previous
  DNAREP1_DM / TART_DV annotation controls. No family inference from
  the index number or broad TE class.
* Revisit all 134 original pairs together. Recheck available assembly pairs
  separately as a technical check only. Report a single strongest joint
  reference per pair. Near matches failing filters remain unconfirmed.
* Synthetic challenge, Python random seed 801624. Sample 192 distinct
  unblocked library records of ≥245 unambiguous bases. Cross four lengths
  (115, 145, 185, 245) with four shared substitution probabilities (20, 25,
  30, 35%), 12 replicates each. Introduce one shared random single-base
  deletion and insertion and 3% independent substitutions per descendant.
  Reverse complement the second carrier. Compare recovery of the exact
  source reference (any qualifying hit) with the alpha.9 paired BLASTN
  rule, DUST on. Also compare union recovery to assess an add-on.
* Stress test correlated background with four dinucleotide-preserving
  shuffles of each historical yakuba fragment. Pair each with its reverse
  complement. Additionally test 48 discordant pairs from opposite ends
  (145 bp each) of unblocked records ≥600 bp. Score each panel as a batch.
  Count any unblocked joint lead, even a wrong reference, on these controls.
  Discordant ends can contain true repeats. No tuning on these results.
