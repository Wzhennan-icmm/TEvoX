# Alpha.19 independent copy test and evaluation plan

Freeze before running the evaluation. Keep all older decisions and both
family exclusions. Recovery is for secondary review. It cannot supply
orthology, a known TE label, or an inferred ancestral insertion by itself.

* Start from two or more aligned carrier groups, plus physically independent
  blocks of non-focal copies. Collapse within block, abstain on mixed
  family assignments and self-support. Treat anonymous copies, aliases of
  excluded families, and the veto label as competitors, never as positive
  family evidence. Prefer independent ascertainment from external sequence.
  Similarity-selected copies at most give an exploratory ranking.
* Form the family profile without the carriers. Require support from at
  least three blocks and a two-thirds majority of called blocks, and
  retain the unanimous carrier at positions with at least two calls.
  Infer periods 1..12 with at least two units, from the profile alone.
  Use a four-base periodic template with independent substitutions and
  marginalize over the template, with a fixed per-base drift of 0.12.
  Require positive log evidence over a uniform random sequence. Keep
  all periods within 2 log units of the maximum. No choice of the most
  favorable carrier score across periods.
* Compare carrier to copy consensus by the exact distribution of matches,
  conditional on joint carrier column exchangeability within each phase.
  Mask uncalled consensus positions. Require at least two shared deviations
  from the strict phase majority corroborated together by ≥3 independent
  blocks. Require ≥75% called overlap and ≥80% agreement across that overlap.
  Use the largest tail across plausible periods. Report a secondary priority
  cutoff 0.01, plus Bonferroni correction across family tests and all
  declared original loci. Do not promote hits in the presence of credible
  family rivals. These tails are conditional on fixed alignments, donor
  profiles and an adequate period model.
* Compare against the alpha.18 single aligned reference and its native
  0.05 interruption rule, as well as a single-copy ablation under the new
  test with only the independent-block minimum waived. Fixed holdout seed
  190712. 512 matched pairs, 128 per length (24/32/40/56), shared unit of
  3–12 bases, two independent realizations at 8 or 16 percent divergence.
  Use one as the source of seven independently degraded copies (12 or
  20 percent substitutions), then draw carriers from this or the other
  realization, with 4 percent shared and 4 percent private changes.
  Include an otherwise identical duplicate block. Report every case even
  if the period could not be determined. Include a separate stress set
  (seed 190713) with two competing families, missing columns and local
  duplicate records. Report wrong families as errors. Do not select
  parameters from these sets. Verify selection on negative controls.
* Also revisit the previous holdout using additional simulated copies
  of the matched reference. Distinguish truth-given positions from the
  actual search-selected winners. Do not treat this as fresh validation.
  Inspect empirical G and R cases and independently anchored groups when
  available. Keep each family and each candidate tied to its own evidence.
