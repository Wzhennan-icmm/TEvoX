# Changelog

## 0.5.0-alpha.23 — Sample-aware breakpoints and nested Pao history

- Add optional `tevox-mixture` with strand, molecule, two-arm uniqueness,
  deletion equivalence, duplicate and shifted-breakpoint checks.
- Compare the original Tai18E2 pool with four PacBio movies from a
  second sample and check junctions with short reads from the first.
- Recover outer Pao boundaries and compare copy trees after masking
  the short core. Report S032538 as complex in the second sample.
- Include a separate 120-case simulation and offline replay. Preserve
  family exclusions, mapping defaults and phylogenetic characters.

## 0.5.0-alpha.22 — Read-backed junctions and nested short repeats

- Add `tevox-reads` with whole-assembly competition, molecule grouping,
  dual-window CIGAR checks and explicit conflicts for assembled alleles.
- Reconstruct a short family across 17 fly species, compare outer Pao
  anchors, screen 42 host backgrounds and test 37 loci for projection.
- Audit 981,966 PacBio spots, including the two S032538 states. Keep
  missing and conflicting evidence separate. Preserve tree defaults.

## 0.5.0-alpha.21 — Local variation graphs and non-autonomous TE discovery

- Add `tevox-graph`, colored 128 bp donor paths, GFA output and
  strand-aware breakpoint checks with independent arm placement.
- Add `tevox-nonauto`, carrier exclusion, host and reference safeguards,
  copy-level terminal consensus and conditional duplication tests.
- Audit the physical MARINA windows, local cross-species connections,
  three real transfer panels and two paired simulation streams.
- Screen 2,161 fly hypotheses and two controls. Independently search
  both GCF genomes for inverted ends and revisit 15 representatives
  at orthologous loci. Preserve the double family exclusion and tree.

## 0.5.0-alpha.20 — Conditional host blocks and transcript screening

- Add `tevox-structural` with bidirectional local placement checks,
  independent arm anchors, separate ancestral blocks and sensitivity to
  the phylogenetic grouping and short haplotype.
- Add `tevox-purify` with cross-species splice support, optional reciprocal
  gene pairs, interval masking, excluded competitors and regenerated
  sequence digests and signed memberships.
- Benchmark structural interventions on two simulated panels and compare
  host detection on two disjoint sets of spliced transcripts. Revisit
  the MARINA breakpoint and 22 candidate intervals in three relatives.
- Flag the R001713 nanos match across five Copia entries. Retain the
  two-family exclusion and existing tree inputs.

## 0.5.0-alpha.19 — Distant host transfer and replicated interruptions

- Add `tevox-continuity` with multiscale alignments, gapless core checks,
  donor perturbations, alternative placements and shuffled-window controls.
- Add `tevox-replicate` with physical block collapse, carrier-independent
  period inference, exact within-phase match tails and competition rules.
- Compare the new transfer against distant chromosome-arm landmarks and
  simulated disruptions. Recheck MARINA with 45 kb windows and reciprocal
  genome-wide anchors. Preserve unresolved states.
- Benchmark independently degraded copies, masked natural tracts and
  repeated host sequence. Flag coding conflicts at R000259, R001486 and
  R001713. Keep historical decisions and tree input unchanged.

## 0.5.0-alpha.18 — Candidate ancestral junctions and short-repeat backgrounds

- Add `tevox-breakpoint` for projected carrier boundaries, shared and individual
  optima, short replacements, alternative scores and omitted comparators.
- Add `tevox-host` for donor-supported junction searches, coordinate
  perturbations, duplicate checks and shuffled distal-window controls.
- Add `tevox-period` for period-preserving whole-library searches on a
  complete signed joint profile panel. Keep unresolved repeats separate.
- Compare adjacent TA targets, close relatives, ectopic copies, genome-wide
  recurrence and shared interruptions. Include deterministic challenges and
  feature replay. No changes to tree characters or mapping defaults.

## 0.5.0-alpha.17 — Cross-species TE families and genome-wide nominations

- Add `tevox-families` for reciprocal homology clustering with signed,
  all-pairs consistency, fragment diagnostics and propagated exclusions.
- Add optional `--families` and `--deep` to `tevox-ultrashort`. Retain raw
  competition and support legacy replay. Carry cluster IDs through `tevox-origin`.
- Add `tevox-discover` and a C++17 scanner for paired genomic length changes
  with ambiguous placements and one-control observations recorded separately.
- Audit both carriers against RefSeq, three close controls and nine more
  genomes. Retain a single MARINA region as a lead. No phylogenetic calls
  changed. See `studies/validation/rediscovery` for the study and replay.

## 0.5.0-alpha.16 — Short TE homology and intron evidence

- Add optional `tevox-ultrashort` with lineage-aware profiles, dinucleotide
  permutation ranks, competing references and historical exclusions.
- Add `tevox-origin` for separate review of coding introns, dispersed
  matches and independent joins. It leaves phylogenetic states unchanged.
- Compare 18 RefSeq translation sets and 16 GFFs. Include a seedless
  U000824 copy search, simulation and natural fragment truncation tests.
  See [study results](docs/ORIGIN.zh-CN.md).

## 0.5.0-alpha.15 — Assembly comparison and lineage-aware fragments

- Audit exact, uniquely embedded assembly components and translate interval
  coordinates with `tevox-alias`. Compare independently reported sites
  across assemblies using `tevox-concordance`.
- Reconstruct observed fragment columns with one vote per lineage and
  reject competing hits, host extensions and excluded families using
  `tevox-mosaic`. Add explicit `tevox-ancestor --unseen-targets` mode,
  rejecting targets already audited at the requested stage.
- Validate two more outgroups and a different D. elegans sample.
  Include a separate two-arm search, local background controls, four
  additional carrier assemblies and a post hoc exon junction audit.
  See [study results](docs/RECONSTRUCTION.zh-CN.md).

## 0.5.0-alpha.14 — Ancestral flanks and repeat discovery

- Reconstruct homologous flank columns with a JC69 model and explicit
  uncertainty masks. Require observed DNA and independent reciprocal
  evidence for additional terminal calls. Keep review hits separate.
- Search for dispersed repeats with paired probes, host-context filters
  and explicit exclusion regions. Add genome-wide short-repeat and
  structural LTR validation workflows.
- Compare an unseen simulation, a matched extant-leaf control and
  real fly assemblies. Report the exact-contig sensitivity analysis
  separately from the original seven-outgroup study.
- Provide [documentation and validation](docs/ANCESTOR.zh-CN.md).

## 0.5.0-alpha.13 — Successive references, copy identity and ancient fragments

- Add `tevox-multihop` for staged alignments and reciprocal returns through
  complete paths. Expand acyclic dependencies in `tevox-joint`, including
  leave-one-group-out tests. Preserve all existing single-stage defaults.
- Report additional disjoint return paths with `tevox-relay` in a separate
  review file. Keep these candidates outside downstream inference.
- Add `tevox-copy` to evaluate competing copies using ordered long flanks
  and reject overlapping projections. Add `tevox-relic` for collinear
  pairs of interrupted TE fragments with dual-family exclusions.
- Document simulated comparisons, fly projections, chromosome searches,
  family and assembly controls and six tree fits. See the
  [methods and results](docs/MULTIHOP.zh-CN.md).

## 0.5.0-alpha.12 — Intermediate references and local synteny

- Add `tevox-bridge` for direct and intermediate projections, bilateral
  anchor chains and per-locus audits. Preserve original source identities.
- Add `tevox-bridge-check` to verify forward candidates against original
  and intermediate assemblies with disjoint distal windows.
- Track dependent calls in `tevox-joint`. They can veto conflicts but
  cannot supply an independent vote. Group deletions follow dependencies.
- Release two held-out simulations, long homology stress controls, fly
  mapping and tree comparisons and a separate search for TE evidence.
  See the [results and limits](docs/BRIDGE.zh-CN.md).

## 0.5.0-alpha.11 — Distant localization and joint outgroups

- Add `tevox-locate` for strand-aware breakpoint projection across templates
  and seeds. Require bilateral distal evidence by default. Retain the old
  study scripts to reproduce the original reverse-coordinate behavior.
- Add `tevox-reciprocal` for two nonoverlapping return windows and
  `tevox-joint` for grouped polarization with conflict veto, exact rooted
  inference, linkage resampling and leave-one-group-out tests.
- Evaluate the five fly ingroup assemblies against seven outgroups, with
  separate TE and untyped indel analyses. Release the validation scripts,
  held-out simulations and reverse-coordinate controls. Read the
  [evidence and limitations](docs/OUTGROUPS.zh-CN.md).

## 0.5.0-alpha.10 — Ancient fragment screening and indel controls

- Add the optional paired `tevox-ancient` scanner with spaced seeds, exhaustive
  local alignment, composition checks and a reference exclusion list.
- Recheck fly candidates with Dfam 4.0 and nonlocal repeat controls.
  No new family was verified at P09 or P10.
- Evaluate unpolarized indels separately with outgroup, linkage and
  masking controls. Keep the TE tree pipeline and schema unchanged.

## 0.5.0-alpha.9 — Reciprocal remapping and family exclusion

- Add `tevox-remap` for single-species remapping with independent flank
  queries, competing-hit checks and reciprocal validation.
- Add optional exclusions in the family sensitivity study while retaining
  alpha.8 defaults. Verify the fits with an independent tree enumeration.
- Check 14 priority intervals, 120 further candidates, four newer carrier
  assemblies, nine additional species and nine TE reference libraries.
  See [reproduction and limitations](studies/validation/references/README.md).

## 0.5.0-alpha.8 — Empty-site verification and TE family sensitivity

- Add optional `tevox-verify` to check a junction against a target assembly
  with BLAST+ and both distal flanks with minimap2. Mask unsupported
  chain-derived empty sites as unknown and retain the original evidence.
- Add optional `tevox-refine` for bilateral locus proposals, local cut and
  body checks, consensus overlap and repeatable family exclusions.
- Add a locked local simulation, six-genome reanalysis, family and linkage
  resampling, family deletion tests and an independent TE reference screen.
  See [results and reproduction](studies/validation/independent/README.md).
  Keep current graph and tree defaults.

## 0.5.0-alpha.7 — TE fragments and distant orthology

- Add optional `tevox-fragments` with repeat-consensus checks, stricter
  handling of truncated IDs, reversible member mapping and BED8 outputs.
- Add `tevox-orthology` for two-sided reference-chain projections. Mask
  ambiguous mappings and separate records with repeated numeric IDs.
  Extend an existing single-copy graph conservatively or build a new table.
- Add `tevox-tree --method insertion` with exact rooted compatibility search
  for 4–7 tips, shared unrooted splits and full bootstrap refits.
- Compare 16 six-fly analyses and provide holdout simulation, alternative
  mapping, family removal, physical linkage and outgroup masking checks.
  Existing defaults are unchanged.

## 0.5.0-alpha.6 — distant comparisons and sparse insertion evidence

- Add `tevox-distant` for intact TE windows, two-sided checks and placement
  conflict screening. Preserve original PAF/delta files and graph defaults.
- Restrict directed `te-paf` alignments to their named TE. Prevent reverse
  projections and DNA synteny anchors from these supplemental windows.
- Add optional `--strict-junctions` and report it in run metadata. Use strict
  tests on all targeted paths independently of this option.
- Add `tevox-tree --method compatibility` for 4–7 genomes, exact ties and
  full locus bootstrap refits. Preserve the Jaccard and quartet methods.
- Include two held-out synthetic runs, location checks against UCSC chains,
  six-fly tree comparisons, two primate regions and reproducible tests.

## 0.5.0-alpha.5 — real species trees and quartet inference

- Add opt-in maximum quartet agreement with strict consensus, branch
  evidence checks, raw vote tables and per-replicate refitting for 4–12 tips.
  Leave Jaccard neighbor joining as the default.
- Compare both methods on the same TE states from seven primate assemblies
  and six fly assemblies. Include an independent topology scorer, data
  provenance, simulations, regional comparisons and reproduction scripts.
- Reuse the oriented EQX CIGAR and projection index for identity calculations.
  Release unused CIGAR capacity and index native evidence IDs across
  alignment files to avoid a linear scan at each insertion. Preserve the
  separate cs and fallback paths.

## 0.5.0-alpha.4 — shared insertions and phylogeny

- Add `tevox-tree` for two-genome insertion sharing, nearest sampled partners,
  neighbor joining, external rooting and seeded locus bootstrap support.
- Report filtered characters, rejected loci, distances, tree splits, Newick,
  SVG and input/output provenance. Preserve uncertainty at missing sites.
- Add filtered-matrix input to `tevox-phylo`. Handle polytomies without
  order effects, assign unique event node IDs and report globally optimal
  possible states under binary parsimony.
- Add simulation and real pair checks. The alpha.3 locus inference engine
  and its evidence schemas remain unchanged.

## 0.5.0-alpha.3 — accuracy development

- Default to v2 with joint matching and partitioning, membership-based graph
  retention and guarded MCScanX anchor-crossing support.
- Add opt-in DNA brackets with explicit chromosome assignments for extra
  copy slots. Keep ordinary fallback quotas when support is incomplete.
- Tighten empty and unannotated-present decisions and handle alignment
  boundary deletions. Preserve the legacy engine and its 1.2.0 tables.
- Add v2 evidence schema 1.3.0, paired simulations and public data checks.
  See the [accuracy report](docs/ACCURACY_V2.zh-CN.md) for measured limits.

## Unreleased integration — 2026-10-06

- reject invalid GFF coordinates before converting a one-based start, so
  `INT64_MIN` cannot overflow; preserve diagnostics and completion-marker gates;
- normalize native negative-strand PAF cg/cs operations to query-forward
  traversal, fixing asymmetric indel projection;
- report a missing local identity method when a local window contains no
  aligned bases, even if the full alignment has an exact CIGAR; inference
  still treats these unsupported windows as uncallable;
- index per-locus output rows and long CIGAR paths; differential tests compare
  all 17 TSVs with linear traversal on both strands;
- stream TSV output through checked gzip child processes and teach Python
  readers to read compressed tables without materializing them;
- support isolated builds, read-only sources, Python 3.8+, staged helper
  installation and native Intel/ARM/Universal macOS packages;
- retain the Hungarian exact threshold: **both sides** must contain at most
  `--exact-match-nodes` nodes, not merely one side.
- add version-bound published-genome preparation, resume-integrity checks,
  lossless result archiving, external GIAB/PCR state evaluation and controlled
  copy-context/scale studies; preserve uncalibrated model status.

## 0.5.0-alpha.2 — 2026-08-02

- added a run-independent semantic truth contract and multi-run evaluator for
  candidate generation/scores, B-cubed/ARI/pairwise locus reconstruction,
  three-axis states, empty sites, breakpoints and callability–accuracy;
- froze dataset genome/taxon truth and pre-parse FASTA, annotation, alignment,
  manifest and MCScanX gene/collinearity SHA-256 values; inputs are rechecked
  before analysis/output, recorded with canonical absolute paths, and
  benchmark runs fail on assembly drift;
- made candidate truth scope/sampling explicit, counted partial-truth
  prediction-only pairs, accepted zero-prediction methods as all-missing, and
  prevented missing nodes/classes and tied score bins from inflating metrics;
- gated state scoring on reciprocal unique-majority locus mappings, retained
  missing calls as `NO_PREDICTION`, excluded biological `UNKNOWN` from empty
  FDR, and fail closed on unsupported multi-copy state coordinates;
- added safe untruncated raw-feature export with candidate-generator,
  assembly, annotation and input checksums, while excluding downstream model,
  selection, solver and locus fields; export schema 1.1 rebuilds raw features,
  preserves unlabelled candidates and commits hashed TSVs via a JSON marker;
- added partition/fold leakage auditing that binds shared TEs, reciprocal
  pairs, ancestral events, loci, homology groups, validation batches and
  clades, with strict candidate/locus-truth cross-checks and external taxon
  isolation by default;
- expanded the run-local uncalibrated score audit with AUPRC, equal-mass ECE,
  diagnostic calibration intercept/slope, truth coverage and deterministic
  group-bootstrap confidence intervals;
- corrected direct relation rows to use final component membership even when
  the direct edge was not selected, and stopped classifying nested/overlapping
  annotations as tandem copies;
- blocked distinct same-genome/same-contig TEs—including adjacent, overlapping
  and nested annotations—from entering one locus through a third-node bridge,
  except under explicit distinct strong contexts in one known HMG/WGD node and
  known distinct subgenomes; allelic haplotypes cannot invoke the exception,
  and gated WGD pairs cannot be relabelled tandem by proximity;
- rejected input/output and output/output path, symlink and hard-link aliases,
  checked every output close, and made `run.json` an atomic last-written marker
  so failed reruns cannot retain a stale completion record;
- documented the reserved `.tvm` frozen-model contract without fitting,
  loading or shipping a calibrated model; schema 1.2.0 and
  `BUILTIN_UNCALIBRATED_V1` remain unchanged.

## 0.5.0-alpha.1 — 2026-08-01

- added missing-aware candidate features and normalized three-axis observation
  scores under the explicit `BUILTIN_UNCALIBRATED_V1` contract;
- added exact Hungarian one-to-one matching within strong MCScanX copy-context
  pairs, including alternative-candidate assignment, hard-gate prefiltering
  and a deterministic, visibly labelled large-block fallback;
- replaced the greedy locus forest with component-wise constrained partition
  optimization: exhaustive optimal search for bounded components and a
  deterministic heuristic with objective, upper bound and relative gap for
  larger components;
- added normalized relationship scores for ortholog, WGD homeolog, allelic,
  tandem, segmental, transposed and unknown classes, including prediction sets,
  entropy and out-of-domain flags;
- introduced schema 1.2.0 sidecars for observation scores, candidate features,
  relations and solver diagnostics plus stable edge/matching/relation/solver
  identities;
- separated report candidate truncation from graph candidate pruning so output
  size controls cannot silently alter inferred edges or loci;
- added a truth-controlled graph where the exact solver recovers the global
  optimum missed by greedy selection, plus matching fallback, order-invariance
  and schema-integrity regression tests;
- retained v0.4 state/claimability gates and prohibited probability/posterior
  wording until independent holdout calibration exists.

## 0.4.0-alpha.1 — 2026-08-01

- added strict MUMmer4 NUCMER `.delta` import with file-header direction
  verification, while keeping aggregate alignment identity, local identity and
  mapping confidence as separate evidence fields;
- added strict MCScanX collinearity import and normalized gene tables as an
  independent synteny prior that cannot by itself produce base-level state
  calls or confirmed empty sites;
- introduced stable homology groups and copy contexts across genome,
  subgenome, haplotype, syntenic copy and WGD-node metadata;
- constrained graph merges by copy context and made metadata conflicts
  explicit rather than silently choosing one annotation;
- added sparse FASTA gap indexes, alignment/TE interval indexes, deterministic
  bounded top-K candidates and deduplicated edge-support aggregation;
- introduced schema 1.1.0 sidecars for synteny blocks, anchors, copy contexts
  and TE-to-context assignments, with provider provenance and performance
  counters;
- expanded regression tests for delta parsing, MCScanX order invariance, WGD
  copy slots, context ambiguity, top-K equivalence and index boundaries.

## 0.3.0-alpha.1 — 2026-08-01

- corrected minimap2/PAF direction documentation and added direction checks;
- added exact local identity parsing from `cs:Z` and `=X`, with explicit NA for
  ordinary `M` CIGARs;
- treated MAPQ 255 as missing and grouped native/derived reverse evidence so a
  synthetic reverse cannot earn reciprocal support;
- required 50% reciprocal TE overlap, fixed contig-edge flanks, prevented
  adjacent-TE merges and unknown-family bridging;
- made graph inference invariant to manifest, annotation and PAF record order;
- introduced schema 1.0.0 with evidence, candidate, decision, instance and run
  provenance tables plus three-axis state and claimability gates;
- expanded regression and schema-integrity tests for all v0.3 correctness bugs.

## 0.2.0-alpha.1 — 2026-08-01

- replaced “outside synteny equals unique TE” with locus-level CIGAR evidence;
- added eight uncertainty-aware states and strict input validation;
- added multi-genome graph, component copy quotas and quality diagnostics;
- added Newick/Fitch event candidates, golden tests, sanitizer and CI;
- removed the tracked binary, legacy CLI and obsolete fixtures.
