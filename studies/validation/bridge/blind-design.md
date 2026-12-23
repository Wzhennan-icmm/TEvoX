# Bridge placement simulation plan

Frozen before running any predictions. A is a development set. B and C are
confirmatory, with new independent random seeds and no fitting to their
outputs. No loci from the fly panel or reference tree are used. The primary
comparison is the full candidate method against the alpha.11 default distal
method with k15 and k11 together. A direct-only ablation should isolate the
increment from intermediary templates. Each panel receives the same original
templates for all methods. The true target never supplies a query.

* Seeds for A, B and C are 1528043, 946351 and 3082141 respectively. A has
  128 loci, B and C each have 512 loci. Within each panel balance target
  strand, F/J, lengths 10–19, 20–39, 40–79, 80–180 bp and four divergence
  classes. Substitution probabilities are 12%, 18%, 24%, 30% in A/B and 14%,
  20%, 26%, 32% in C. The two highest classes constitute the distant stratum.
  These are design probabilities before indels, conservation, and variation
  among ingroup templates, not observed sequence distances.
* Generate preoriented, centered query windows with 1,200 bases on each
  side. Four original genomes contribute two full and two joined templates.
  The target and intermediates share an initial branch with probability of
  substitution 0.6 times the design rate in A/B, 0.4 times in C. The terminal
  target rate accounts for reversions. Intermediate terminal rates vary from
  4% to 8%. Intermediate states are independently sampled without using the
  target allele. The simulation includes variable GC, conserved segments and
  small indels in flanks. Generate the target strand and contig IDs separately.
* Treat the first leg as an already estimated placement. For each target
  rate and validity stratum, distribute eight availability slots evenly. One
  slot has no bridge, one has one, two have two, two have three, one has
  three including one displaced center, and one has three including an
  unrelated sequence. M, N and P have distinct group IDs. Their sources are
  the same original genomes. They add mapping evidence, never phylogenetic
  character counts. The assay measures the conditional second leg and its
  adjudication, not the performance of a genome-wide first-leg search.
* Half the sites are callable. Include ordinary loci, indels 3–11 bp from
  the cut, competing local copies and asymmetric changes in flanks. Negative
  cases include duplicated full windows, full windows of opposing states,
  separated flanks, one-sided homology, central N stretches, implausible
  lengths and two kinds of central-window-only decoys. In C the latter can
  extend beyond the 500 bp distal boundary. The only correct response on a
  negative is abstention. Partial-copy positives should select the full locus.
* Run minimap2 2.30 with alpha.11 settings, original windows at k15/w9 and
  k11/w5, intermediates at k11/w5. Predictions read no truth. Score once per
  original locus, including unmapped cases. Correct calls require the exact
  contig, strand and F/J state and both endpoints within 5 bp of truth.
  Count another tally of exact coordinates. Any incorrect call contributes a
  false positive. A wrong call at a callable locus also costs one missed true
  locus. Count false J and false F separately and report negative-call rate.
* Report per-panel precision, recall, F1, distant recall, and strata for case,
  rate, length, strand, state and bridge availability. For differences use
  2,000 paired bootstrap samples of loci, seed 41, empirical 2.5% and 97.5%
  quantiles. Report both new correct calls and losses. No resampling of
  templates as if independent. A recall gain with an increased error count
  must be described as a tradeoff. These simulated rates cannot estimate
  absolute accuracy or recall in real species.
