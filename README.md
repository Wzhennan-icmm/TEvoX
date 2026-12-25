# TEvoX

TEvoX reconstructs transposable-element (TE) loci across assembled genomes
while keeping technical callability, biological state, annotation status and
evidence provenance separate.

[果蝇实战案例 · 样本内多态性与 Pao 嵌套史](docs/wiki/Drosophila-breakpoints-and-Pao.md)
· [Download v0.5.0-alpha.23 and replay data](https://github.com/Wzhennan-icmm/TEvoX/releases/tag/v0.5.0-alpha.23)

**0.5.0-alpha.23** adds the optional `tevox-mixture` command to check
long and short spans per sample with molecule and host filters. Two
Tai18E2 samples support different observations at S033455. Only the
original pool shows both lengths. F0024 still has a competing host.
The Pao reconstruction finds a single occupied background and cannot
determine the ancestral state. Mapping and tree defaults are unchanged.
See the [Chinese report](docs/POPULATION.zh-CN.md) and
[command and replay guide](studies/validation/population/README.md).

Version 0.5.0-alpha.22 added `tevox-reads` to `make install` for testing
assembled alleles with long reads or PAF. The fly study compares
short repeats across 22 assemblies, checks their surrounding Pao copies
and audits two PacBio runs. S032538 has a long allele in *D. yakuba*
and a short candidate in *D. erecta*. No shared insertion passes the
two-family exclusion. Tree and mapping defaults are unchanged.
See the [Chinese report](docs/LONGREADS.zh-CN.md) and
[command and replay guide](studies/validation/longreads/README.md).

Version 0.5.0-alpha.21 added two optional commands to `make install`.
`tevox-graph` searches local variation graphs for a contiguous host
junction, tracks each donor path and checks independent anchors.
`tevox-nonauto` screens dispersed copies for terminal and target-site
structure while withholding the two carriers and flagging host evidence.
On 238 fly coordinate proxies the graph recovered 223 exact positions.
None of nine distant MARINA windows resolved the focal junction.
Neither the carrier panel nor the genome-wide inverted-end search
added a TE character under the two family exclusions. Default tree
inputs remain unchanged. See the [results](docs/PANGRAPH.zh-CN.md)
and [reproduction guide](studies/validation/pangraph/README.md).

Version 0.5.0-alpha.20 added two optional commands. `tevox-structural`
reconstructs supported host sequence blocks across rearranged windows.
`tevox-purify` quarantines reference intervals supported by spliced
host transcripts and retains them as excluded competitors. Both commands
are included in `make install`. Live reconstruction needs BLAST+.
Use repeated `tevox-purify --host SPECIES FASTA GFF3` entries with
minimap2 or supply the measured alignments via `--hits`.
The MARINA center remains unresolved in nine distant windows. Five Copia
reference entries contain the same nanos signal. No additional TE
character qualifies for the yakuba–erecta branch under the two exclusions.
Mapping and tree defaults are unchanged. See the
[Chinese report](docs/STRUCTURE.zh-CN.md) and
[reproduction guide](studies/validation/structure/README.md).

Version 0.5.0-alpha.19 added optional `tevox-continuity` for multiscale
local host transfer and `tevox-replicate` for shared interruptions in
periodic fragments. Use `make install-continuity` to install both commands
and the new C++17 scanner. Exact transfer to the distant fly assembly rose
from 76 to 85 of 96 proxy landmarks. Multiple genomic copies improve
simulated recovery. The natural panel is small and shows no recall gain.
No distant MARINA empty site passed. Review the new nanos coding conflict
at R001713 before using previous truncation controls. Mapping and tree
defaults are unchanged. See the [Chinese report](docs/RECOVERY.zh-CN.md)
and [commands and reproduction guide](studies/validation/recovery/README.md).

Version 0.5.0-alpha.18 added three optional commands. Compare shared and separate
cuts with `tevox-breakpoint`, test host continuity with `tevox-host`, and
check short matches against periodic backgrounds with `tevox-period`.
Use `make install-host install-period install-ultrashort` for fresh scans.
Two nearby MARINA targets can explain the fly data as well as one cut.
No distant empty site passed at that locus. Repeat filtering reduces false
leads while losing genuine repetitive fragments. Mapping and tree defaults
remain unchanged. See the [Chinese report](docs/BREAKPOINT.zh-CN.md) and
[commands and replay](studies/validation/breakpoint/README.md).

Version 0.5.0-alpha.17 added reciprocal cross-species reference clustering
(`tevox-families`) and an annotation-independent search for shared
long alleles (`tevox-discover`). Run `make install-discover install-ultrashort`
for both C++17 helpers. Use `tevox-ultrashort --families members.tsv`
for signed cluster competition. The mapping and tree defaults are unchanged.
In the fly evaluation, MARINA fragments merit follow-up at one locus.
No new independent TE insertion passed the dual exclusions and outgroup checks.
See the [results in Chinese](docs/REDISCOVERY.zh-CN.md) and
[commands and offline replay](studies/validation/rediscovery/README.md).

Version 0.5.0-alpha.16 added `tevox-ultrashort` for calibrated searches of
short, aligned TE fragments and `tevox-origin` for joint review of splice,
copy and outgroup evidence. Build the optional C++17 scanner with
`make install-ultrashort`. Existing mapping and tree defaults are unchanged.
At U000824, 13 species have an annotated intron at the same coding position.
No independent TE insertion passed the exclusions and evidence checks.
See the [Chinese results](docs/ORIGIN.zh-CN.md) and
[offline replay and CLI guide](studies/validation/origin/README.md).

Version 0.5.0-alpha.15 added three optional commands. Use `tevox-alias` to
detect exact scaffold components, `tevox-concordance` to verify reciprocal
placement across two assemblies, and `tevox-mosaic` to reconstruct and
check orthologous long fragments by lineage. The previous defaults remain
available. Two outgroup groups now support a short state at U000824.
The long state matches a splice junction in both target species. No new
independent TE insertion passed the dual exclusion and family checks.
See the [Chinese results](docs/RECONSTRUCTION.zh-CN.md) and
[reproduction guide](studies/validation/reconstruction/README.md).

Version 0.5.0-alpha.14 added `tevox-ancestor` for ancestral flank projection
and `tevox-denovo` for dispersed repeat discovery without a TE library.
Run `make install-ancestor` for the C++17 helper used on fresh genomes.
The original mapping defaults are unchanged. Of 270 unannotated long
alleles in yakuba and erecta, none passed both the independent outgroup
and repeat-family checks after dual exclusion. See the
[Chinese report](docs/ANCESTOR.zh-CN.md) and
[reproduction protocol](studies/validation/ancestor/README.md).

Version 0.5.0-alpha.13 added four optional commands. Use `tevox-multihop`
for successive projections and `tevox-relay` for separate review of
unresolved paths. `tevox-copy` checks alternative copies across assemblies.
`tevox-relic` searches paired interrupted TE fragments. Existing mapping
defaults remain unchanged. In the fly panel, the two intermediate species
gained 69 verified observations in total, while the two most distant
species lost one. We did not identify a new independent TE insertion for
*D. yakuba* and *D. erecta*. See the [Chinese report](docs/MULTIHOP.zh-CN.md)
and [commands and replay](studies/validation/multihop/README.md).

Version 0.5.0-alpha.12 added optional cross-species intermediate references
and local synteny with `tevox-bridge`. Run `tevox-bridge-check` before
using the candidates. The joint model tracks dependent paths and
prevents them from adding independent votes. Existing workflows keep
their defaults.

In two distant fly outgroups, 16 short indel observations passed
bilateral returns, up from 9 under the same check. The new direct
route recovered 14 without intermediates. We found no new independent
TE insertion supporting *D. yakuba* and *D. erecta*. Long local repeats
can pass forward mapping. See the [Chinese report](docs/BRIDGE.zh-CN.md),
[commands and offline replay](studies/validation/bridge/README.md) and
[held-out tests](studies/validation/bridge/blind.md).

Version 0.5.0-alpha.11 added `tevox-locate` for outgroup projections,
`tevox-reciprocal` for independent distal flanks and `tevox-joint` for
rooted inference with grouped outgroups. Install with `make install`.
There is no change to existing graph, tree or schema defaults.

In a seven-outgroup fly analysis, 10 untyped short indels across 10
linkage blocks supported the *D. yakuba* and *D. erecta* clade after
reciprocal and exclusion checks. All ten had the short allele in those
species. The TE-only analysis after both family exclusions remained
unresolved. See the [Chinese study](docs/OUTGROUPS.zh-CN.md),
[CLI and replay instructions](studies/validation/outgroups/README.md)
and [coordinate-corrected benchmark](studies/validation/outgroups/blind_corrected.md).

Version 0.5.0-alpha.10 added optional `tevox-ancient` for paired, degraded
TE fragment screening. The fly study found no additional validated family
at P09 or P10. A separate short-indel analysis recovered the reference
topology with five alternative outgroups. The original distant outgroup
remained sensitive to the mapping rule. See the [Chinese report](docs/ANCIENT.zh-CN.md)
and [replay instructions](studies/validation/ancient/README.md).
Graph and tree defaults are unchanged.

For the optional scanner, use a C++17 compiler and Python 3.8+.

```bash
make ancient-scan
python3 scripts/tevox_ancient.py --scanner build/tevox-ancient-scan \
  --queries fragments.fa --library library.fa --pairs pairs.tsv --output leads.tsv
```

Use `make install-ancient PREFIX="$HOME/.local"` to install both the scanner
and helper. The tab-separated header is `locus_id`, `left_id`, `right_id`.
The latter two columns identify different carriers. See the
[screening rules and exclusions](studies/validation/ancient/detector.md).
A screening lead needs separate validation before phylogenetic use.

Version 0.5.0-alpha.9 added optional `tevox-remap` for reciprocal interval
validation and a repeatable family exclusion option in the validation study.
Four newer carrier assemblies and nine species-specific TE libraries
were used to check previously shortlisted fly candidates. None qualified
as an independent TE insertion linking *D. yakuba* and *D. erecta* after
excluding DNAREP1_DM and TART_DV. Read the [study](studies/validation/references/README.md)
and [Chinese report](docs/REFERENCES.zh-CN.md). Graph and tree defaults are unchanged.

Version 0.5.0-alpha.8 added optional `tevox-verify` for whole-genome checks of
chain-derived empty sites, and `tevox-refine` for local junctions and
family-traceable insertion evidence. After excluding DNAREP1_DM, the
six-fly analysis could not reliably group *D. yakuba* and *D. erecta*.
Only *D. simulans* and *D. sechellia* passed all stability checks in the
combined screen. Existing inference defaults remain unchanged.
See [usage and validation](studies/validation/independent/README.md)
and the [Chinese report](docs/INDEPENDENT.zh-CN.md).

Version 0.5.0-alpha.7 added optional [fragment merging and bilateral projection](#orthology-through-a-common-reference)
and a single-insertion compatibility model for 4–7 samples. On the existing
six-fly panel the combined analysis recovered all three reference splits.
One depends strongly on a single repeat family. See the
[Chinese report](docs/ORTHOLOGY.zh-CN.md) and
[reproducible controls](studies/validation/orthology/README.md).
The existing graph options and default Jaccard tree are unchanged.

Version 0.5.0-alpha.6 added [targeted distant alignments](#distant-alignments),
optional strict junction checks, and exact maximum compatibility for
4–7 genomes. See the [validation report in Chinese](docs/DISTANT.zh-CN.md)
and [replay instructions](studies/validation/distant/README.md).
Ordinary v2 graph and pair inference, and the default Jaccard tree, are unchanged.

Version 0.5.0-alpha.5 introduced a quartet estimator for 4–12 genomes,
a [real-data comparison](docs/REAL_PHYLOGENY.zh-CN.md) with primate and
Drosophila species trees, and lower memory use for EQX alignments.
See [shared-insertion comparisons and trees](#state-and-phylogeny)
and the [Chinese guide](docs/TE_TREE.zh-CN.md) for examples.

The core defaults to `--inference v2` with joint locus inference
and stricter empty-site checks. DNA synteny is optional. See the [Chinese accuracy report and usage
guide](docs/ACCURACY_V2.zh-CN.md) and the [frozen challenge](studies/validation/challenge.md).
The largest measured gain requires independent DNA alignments and a trusted
chromosome map. Plain runs without copy evidence retained the same mean
locus F1 on that challenge.

TEvoX also provides the following evaluation and model-preparation features.

- explicit missing-aware candidate and three-axis observation feature tables;
- a versioned `BUILTIN_UNCALIBRATED_V1` membership score;
- exact Hungarian one-to-one matching within MCScanX copy-context pairs when
  both sides fit the configured threshold, with a labelled fallback otherwise;
- exact constrained component optimization for small retained graphs, conditional
  on prior candidate pruning and block matching, and a labelled deterministic
  fallback for larger graphs;
- semantic truth and multi-run benchmark manifests that never join truth by a
  generated TEvoX ID;
- B-cubed/ARI locus, three-axis state, empty-site, breakpoint,
  callability–accuracy, AUPRC and score-diagnostic metrics;
- raw pre-decision feature export with reconstructed feature checks, a frozen
  candidate-generator contract and pre-parse/rechecked input SHA-256 binding;
- partition/fold leakage auditing across TE, event, locus, homology group,
  batch, clade and external taxa, with strict locus-truth binding;
- corrected final-locus relation labelling, nested/tandem separation and a
  hard negative against distinct same-contig TE bridge merges, with an
  explicit non-allelic WGD-copy exception;
- `ORTHOLOG`, `WGD_HOMEOLOG`, `ALLELIC`, tandem and `UNKNOWN` relation score
  columns; segmental is reserved, while transposed is tentative/out-of-domain
  and neither is an independently validated call;
- prediction sets, entropy, out-of-domain flags, solver objective/bound/gap;
- legacy schema `1.2.0` and v2 schema `1.3.0` with auditable copy evidence.

> Alpha status: the state rules and schema have regression coverage, but the
> built-in inference scores are explicitly uncalibrated and are not posterior
> probabilities. The discrete state/claimability safety gates remain
> authoritative. Publication-level calibration, simulation and biological
> benchmarks remain future work. Bundled truth fixtures verify the
> evaluator and optimizer; they are not independent biological validation.

See the [integration validation report](docs/INTEGRATION_VALIDATION.zh-CN.md)
for the completed platform, five-pair and limited external-truth evaluations,
and the [merge and release gates](docs/MERGE_RELEASE_GATES.zh-CN.md) for the
remaining requirements. `OPTIMAL` refers to retained candidates only. Legacy
matching also limits which candidates reach component optimization.

## Build and test

This integration branch includes coordinate validation, negative-strand PAF
corrections, large-output performance improvements and streaming compressed
tables (`--gzip-output`). See [platform build instructions](docs/PLATFORMS.md)
for CentOS 7/8, Rocky 8/9/10, Ubuntu 20.04+ and native/Universal macOS builds.
Python 3.8+ is required for tests and helpers; the C core has no Python
dependency. The alpha version string is retained until a release is made.

```bash
make
make check
make asan
```

The C core has no runtime library dependencies. Python 3 is used by schema,
benchmark, model-preparation and exploratory phylogeny helpers.

## Pairwise DNA alignment

TEvoX pair mode defines genome A as alignment **query** and genome B as
alignment **target/reference**.

### minimap2 / PAF

minimap2 takes the target first, so use:

```bash
minimap2 -cx asm5 --cs=long B.fa A.fa > A_query_B_target.paf

./tevox pair \
  --genome-a A --fasta-a A.fa --te-a A.te.gff3 \
  --genome-b B --fasta-b B.fa --te-b B.te.gff3 \
  --paf A_query_B_target.paf --output results/A_B
```

`cg:Z` is mandatory and `cs:Z` is recommended. Local identity comes only from
`cs:Z` or an exact `=`/`X` CIGAR; ordinary `M` makes `local_identity=.`. PAF
MAPQ 255 is missing, not a high-confidence value.

### MUMmer4 / NUCMER delta

`nucmer` likewise takes the reference/target first:

```bash
nucmer -p A_query_B_target B.fa A.fa

./tevox pair \
  --genome-a A --fasta-a A.fa --te-a A.te.gff3 \
  --genome-b B --fasta-b B.fa --te-b B.te.gff3 \
  --alignment A_query_B_target.delta --alignment-format delta \
  --output results/A_B_delta
```

TEvoX accepts strict `NUCMER` delta only; `PROMER` is rejected. Delta error
counts produce `alignment_identity` with method `DELTA_ERROR_COUNT`, but delta
does not identify individual substitutions. Consequently `local_identity` and
MAPQ are missing. An unambiguous passing delta alignment can establish
`UNIQUE_ALIGNMENT` for annotated presence/discordance, but cannot by itself
produce `EMPTY_SITE_CONFIRMED`, unannotated sequence presence or a structural
alternative claim.

The delta header must list the target/reference FASTA first and query FASTA
second. TEvoX compares canonical paths when they resolve; otherwise it permits
basename matching only when the two expected FASTA basenames are distinct.
Unresolved equal basenames are rejected because their direction cannot be
verified. Using absolute FASTA paths in the `nucmer` command gives the strongest
validation.

One native alignment direction is sufficient. TEvoX creates a dependent
reverse traversal with the same `evidence_group_id`; only separately generated
opposite native records can earn independent reciprocal support.

## Multi-genome alignment and MCScanX context

`genomes.tsv`:

```text
genome_id	fasta	te_annotation	max_locus_copies
A	A.fa	A.te.gff3	1
B	B.fa	B.te.gff3	1
```

`alignments.tsv` supports the v0.4 four-column form (the v0.3 three-column PAF
form remains accepted):

```text
query_id	target_id	format	path
A	B	paf	A_query_B_target.paf
A	B	delta	A_query_B_target.delta
```

An MCScanX source uses a normalized gene table plus native `.collinearity`:

```text
source_id	format	collinearity	genes	wgd_node
wgd_layer_1	mcscanx	cohort.collinearity	genes.tsv	WGD1
```

```text
genome_id	gene_id	contig	start	end	strand	subgenome_id	haplotype_id
A	A_gene1	chr1	100	200	+	A	hap1
B	B_gene1	chr1	110	210	+	B1	hap1
```

Gene coordinates are explicitly 0-based half-open. MCScanX emits unqualified
gene IDs, so v0.4 requires gene IDs to be globally unique; prefix them by
genome before running MCScanX.

```bash
./tevox graph --manifest genomes.tsv \
  --alignments alignments.tsv \
  --synteny synteny.sources.tsv \
  --output results/cohort
```

MCScanX supplies only a locus/copy-context prior. It never supplies base-level
presence or absence and MCScanX-only runs cannot emit
`EMPTY_SITE_CONFIRMED`. A candidate relation is strong when both TEs are
bracketed by consecutive anchors in `PASS` contexts. Metadata conflicts become
`AMBIGUOUS`. In v2, pairs crossing the same single matched anchor can also
gain graph support when the neighboring anchors, unique contexts and local
sequence evidence agree. Other block-interior and missing contexts remain neutral.

`max_locus_copies` remains a fallback for TEs without a strong context. Strong
contexts replace it with one slot per stable `context_id`; different WGD copy
contexts may coexist, while two members of the same context cannot be merged.
`copy001` labels are display order only and must not be used as join keys.

Current context consolidation merges near-duplicate block sides with at least
80% reciprocal span overlap and 50% anchor Jaccard. It does not yet stitch all
adjacent fragmented MCScanX blocks, so fragmented inputs can over-segment copy
contexts. Inspect `contexts.tsv` before biological interpretation.

### Optional DNA synteny

With no MCScanX source, use separate left and right PAF alignments to
support copies on different chromosomes. Supply a tab-separated mapping of
FASTA contigs to known chromosomes. Unplaced contigs, tied anchors, or missing
chromosome assignments cannot create extra copy slots.

```text
genome_id	contig	chromosome_id
A	chr1	1
B	seq1	1
B	seq2	2
```

```bash
./tevox graph --manifest genomes.tsv --alignments alignments.tsv \
  --inference v2 --dna-synteny --chromosome-map chromosomes.tsv \
  --output results/cohort_dna
```

DNA synteny is opt-in and mutually exclusive with `--synteny`. One long
alignment covering both flanks cannot supply the two independent anchors.
For MCScanX, use the preceding graph example with `--inference v2`.
Use `--inference legacy` for the alpha.2 algorithm and TSV headers.

## v0.5 inference

V2 jointly optimizes matching and partitioning on retained edges. It can
reconsider a conflicting initial block match. The following description of
sequential matching applies to the legacy implementation.

Candidate scores preserve missingness, then block-level matching prevents
multiple TEs from competing for one explicit copy slot. The global optimizer
maximizes positive membership log odds subject to family, copy-context, HMG and
fallback-quota constraints. Components with at most 18 active edges are solved
exactly by default; larger components report a heuristic result and a loose
but valid upper-bound gap.

Useful controls are:

```text
--min-membership 0.50
--prediction-mass 0.90
--max-candidates 64
--max-graph-candidates 64
--exact-max-edges 18
--exact-match-nodes 256
--tandem-distance 10000
```

See the exact coefficient, matching, optimization and non-claim contract in
[v0.5 inference](docs/V05_INFERENCE.md).

The legacy single-run audit accepts run-local `candidate_id` truth and reports
coverage, Brier score, log loss, AUROC/AUPRC, equal-width/equal-mass ECE,
calibration diagnostics and optional group-bootstrap intervals:

```bash
python3 scripts/tevox_score_audit.py \
  --features cohort.candidate_features.tsv \
  --truth independent_truth.tsv --output cohort.audit
```

It remains useful for debugging one fixed run, but is not the publication
benchmark because generated IDs and duplicate alignment views are run-local.

For method comparison, one semantic truth bundle can evaluate any number of
runs without duplicating truth:

```bash
python3 scripts/tevox_benchmark.py \
  --datasets benchmark/datasets.tsv --runs benchmark/runs.tsv \
  --output results/benchmark

python3 scripts/tevox_split_audit.py \
  --truth benchmark/truth.candidates.tsv \
  --locus-truth benchmark/truth.members.tsv \
  --splits benchmark/splits.tsv --strict \
  --output results/split_audit.json
```

Training export requires a run produced with both candidate limits disabled:

```bash
./tevox graph ... --max-candidates 0 --max-graph-candidates 0 \
  --output results/cohort_untruncated
mkdir -p model_data
python3 scripts/tevox_export_training.py \
  --prefix results/cohort_untruncated \
  --truth benchmark/truth.candidates.tsv \
  --dataset-id D1 --run-id export-001 --output model_data/cohort
```

The semantic benchmark, split audit and exporter do not fit a model. The
legacy score audit may fit intercept/slope diagnostics, but never writes a
deployable calibrated model. The built-in model remains uncalibrated. See the full
[benchmark contract](docs/BENCHMARK.md) and reserved
[model format](docs/MODEL_FORMAT.md).

## Evidence schema and outputs

Both schemas write these files for prefix `cohort`.

| File | Grain | Purpose |
|---|---|---|
| `cohort.evidence.tsv` | directed alignment observation | PAF/delta provenance, measured and missing features |
| `cohort.observation_scores.tsv` | directed observation | three-axis normalized scores, prediction sets, entropy and OOD |
| `cohort.candidates.tsv` | observation × target TE | reported top-K candidates, graph-retention flag, rank, eligibility and context relation |
| `cohort.candidate_features.tsv` | candidate | observed mask, missing features and membership score |
| `cohort.candidate_contexts.tsv` | candidate | source/target context foreign keys |
| `cohort.decisions.tsv` | source TE × target genome | aggregation and every near-best ambiguity trigger |
| `cohort.edges.tsv` | TE pair | membership, block matching, solver key and selection reason |
| `cohort.relations.tsv` | TE pair | relation score vector, prediction set and locus/edge keys |
| `cohort.solver.tsv` | candidate component | method, status, objective, upper bound and gap |
| `cohort.loci.tsv` | locus | selected graph component |
| `cohort.instances.tsv` | locus × genome | three-axis state, claimability and evidence keys |
| `cohort.synteny.blocks.tsv` | MCScanX block | provider record, block/context and homology-group keys |
| `cohort.synteny.anchors.tsv` | anchor pair | normalized and provider ranks plus E-value |
| `cohort.contexts.tsv` | copy context | genome/subgenome/haplotype/copy/WGD tuple |
| `cohort.te_contexts.tsv` | TE × context | bracketed/interior/ambiguous assignment |
| `cohort.states.tsv` | locus × genome | backward-compatible eight-state view |
| `cohort.summary.tsv` | genome × state | counts |
| `cohort.run.json` | run | atomic completion marker with versions, parameters, frozen input inventory, providers, counts and performance counters |

All coordinates are 0-based half-open. A literal `.` means unobserved or not
applicable and never numeric zero. See [schema](docs/SCHEMA.md),
[input contracts](docs/INPUTS.md), [design](docs/DESIGN.md),
[v0.5 inference](docs/V05_INFERENCE.md),
[benchmark contract](docs/BENCHMARK.md),
[validation](docs/VALIDATION.md) and [roadmap](docs/ROADMAP.md).

The [integration validation report (中文)](docs/INTEGRATION_VALIDATION.zh-CN.md)
records actual Linux/macOS checks, five published-genome pairs, external
GIAB/PCR state subsets and controlled copy-context/scale results. It also
states the remaining probability-calibration and biological polyploid
validation requirements. See the [pair workflow](studies/published-genomes-v05/README.md)
and [validation scripts](studies/validation/README.md) to reproduce the work.

## Distant alignments

Start with one joint v2 graph and the original, uncompressed assemblies,
annotations and genomic PAF or delta files. Use a fresh output directory.
The helper needs minimap2 (tested with 2.30). It does not need a species
tree. Repeat all original graph options when adding the alignments.

```bash
mkdir -p work
./tevox graph --manifest genomes.tsv --alignments alignments.tsv --output work/original
python3 scripts/tevox_distant.py --manifest genomes.tsv --alignments alignments.tsv \
  --states work/original.states.tsv --output work/probes --threads 3
./tevox graph --manifest genomes.tsv --alignments work/probes/alignments.tsv \
  --output work/extended
# Compare the more conservative interpretation of the original paths too
./tevox graph --manifest genomes.tsv --alignments work/probes/alignments.tsv \
  --strict-junctions --output work/strict
```

- The installed command is `tevox-distant`. Only targets with
  `NO_SPANNING_ALIGNMENT` and unambiguous single-copy source annotations
  are probed. Missing annotations alone do not establish absence.
- For large assemblies specify a single `--target GENOME_ID`. The default
  probes all missing targets. In panels with at least three genomes,
  `--scope polymorphic` restricts work to loci with a confirmed empty site
  elsewhere. This introduces ascertainment bias. Avoid this scope for pairs.
- The supplement uses the directed `te-paf` format. Preserve the format
  column when moving the files. Only the intended query TE can use the path.
  The helper returns candidate alignments, never final calls. See
  `audit.tsv`, `candidates.tsv`, `summary.json` and the final graph reports.
- Supplementary paths always use strict junction and missing-annotation checks.
  `--strict-junctions` extends these to ordinary paths in v2. Retained fragments
  can otherwise look empty. Strict checks can also lose true calls, so
  compare coverage as well as precision. Leave the flag off to reproduce
  previous graph behavior on the original alignments.

## Orthology through a common reference

Use these independent optional stages with BED8 annotations. To reconcile
fragments, prepare [insertion and consensus metadata](docs/INPUTS.md#fragment-and-chain-tables)
and rerun the graph on the new manifest. For an existing unmerged graph, skip
the first two commands and use its original manifest and state table.

```bash
python3 scripts/tevox_fragments.py --manifest genomes.tsv --metadata metadata.tsv --output work/merged
./tevox graph --manifest work/merged/genomes.tsv --alignments alignments.tsv \
  --strict-junctions --output work/base
python3 scripts/tevox_orthology.py --manifest work/merged/genomes.tsv --chains chains.tsv \
  --states work/base.states.tsv --output work/extended-states
python3 scripts/tevox_tree.py --states work/extended-states/states.tsv.gz \
  --method insertion --bootstrap 200 --seed 17 --output work/insertion
```

The installed commands are `tevox-fragments` and `tevox-orthology`. With
`--states`, only unplaced single-copy graph cells marked
`NO_SPANNING_ALIGNMENT` can change. The output is a compact tree input.
Keep the original graph for full provenance. Without a graph, the helper
builds loci from reciprocal annotated matches, requiring bilateral evidence
for additional calls. See the [study](studies/validation/orthology/README.md)
for a full comparison including the targeted supplement.

## State and phylogeny

Use one joint TEvoX `pair` or `graph` result. A shared insertion means a
presence at the same reconstructed locus. A family name alone cannot
establish that correspondence. Do not concatenate separately numbered runs.

```bash
# Compare all samples, using either cohort.states.tsv or cohort.instances.tsv
python3 scripts/tevox_tree.py --states results/cohort.states.tsv \
  --output results/relationships --bootstrap 200 --seed 17

# Compare the same data with the optional quartet estimator (4–12 tips)
python3 scripts/tevox_tree.py --states results/cohort.states.tsv \
  --method quartet --output results/quartets --bootstrap 200 --seed 17

# Exact maximum compatibility on a 4–7-tip dataset
python3 scripts/tevox_tree.py --states results/cohort.states.tsv \
  --method compatibility --output results/compatible --bootstrap 200 --seed 17

# Reproduce the bundled eight-tip simulation with a known outgroup
python3 scripts/tevox_tree.py --states tests/data/multi/tree_demo.tsv.gz \
  --outgroup S6 --output results/demo
python3 scripts/tevox_phylo.py --matrix results/demo.matrix.tsv \
  --tree results/demo.tree.nwk --output results/demo_events
```

After installation the commands are `tevox-tree` and `tevox-phylo`.
Choose a fresh prefix for tree inference. Both plain and gzip TSV inputs
are supported. Calls with inadequate evidence remain unknown. By default,
multi-copy loci and reused positive placements are excluded. See
[the input contract](docs/INPUTS.md#phylogeny-input) for details.

- Two samples yield a shared-insertion count, Jaccard similarity and locus
  bootstrap interval in `.pairs.tsv`. Shared empty sites do not inflate the
  similarity. Two samples alone offer no relative ranking.
- Three or more samples also yield the nearest observed partners and, when
  all distances are defined, a neighbor-joining topology in `.tree.nwk`
  and `.tree.svg`. Unsupported splits collapse. The default tree is unrooted.
  Supply an independently justified `--outgroup` before interpreting gains
  or losses. Branches have no time scale.
- For 4–12 samples, `--method quartet` counts 2:2 insertion patterns
  among the four observed tips of each quartet. Unknown calls cannot vote.
  The unique plurality needs at least three votes by default. A dynamic
  program finds the strict consensus of trees matching the most decisive
  quartets, each worth one point. Only local support spanning all tips
  and exceeding opposition can retain a split. Refit every bootstrap
  replicate and contract splits below 70% support by default. Inspect
  `.quartets.tsv` for raw counts and `.splits.tsv` for edge diagnostics.
  The optional `--quartet-coverage groups` allows a representative of
  each incident subtree. This can recover short branches with missing
  calls but also increases false resolutions in some negative controls.
  Pairwise Jaccard reports are identical across methods. In quartet mode
  `--min-union` affects only those reports, and unresolved trees are valid.
- For 4–7 samples, `--method compatibility` enumerates all unrooted binary trees.
  Each locus with at least two presences and two confirmed empty sites scores
  once if an edge separates the known states. Unknowns can fall on either side.
  Keep only splits shared by all highest-scoring trees with at least three
  uniquely assignable loci on every such tree. Refit and recheck these
  conditions at each bootstrap draw. The report gives the number of optima,
  compatible loci and the minimum number of uniquely supporting loci per split.
- For 4–7 samples, `--method insertion` considers every root and scores
  whether a single gain could explain at least two presences and one
  confirmed empty site. All unknown tips are unconstrained. Each locus
  scores at most once per tree. The same unique-support and bootstrap
  requirements apply to shared unrooted splits. The display outgroup has
  no role in optimizing the tree. Deletion, parallel insertion or biased
  missingness can violate this model.
- The original `tevox-phylo --states FILE --tree ROOTED_TREE` workflow
  remains available. Use `--matrix` with the tree helper's filtered matrix
  to preserve the exact calls and locus exclusions used for inference.

The [simulation study](studies/validation/te_tree_validation.md) checks
recovery and over-resolution. Real species relationships can be distorted
by linked insertions, ancestral polymorphism, introgression, parallel
insertions, loss or incorrect orthology. The tree is exploratory.

Licensed under Apache-2.0.
