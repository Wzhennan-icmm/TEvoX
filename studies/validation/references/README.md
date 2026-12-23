# Replicating the two-family exclusion study

Start with the [study design](design.md), [Chinese report](../../../docs/REFERENCES.zh-CN.md),
[14-interval review](review.tsv), [split scores](dual-results.tsv), and
[sequence-screen sensitivity](sensitivity.tsv). Input labels P01–P14 use
the row order of [priority.tsv](priority.tsv). Other labels use the 1-based
row number in [candidates.tsv](candidates.tsv). Repeated assemblies and
related species do not add tips to the six-species tree. Only the original
panel contributes tree characters. No new candidate satisfied the
independent family and boundary criteria.

## Archive replay without download

Unpack this version's validation archive in the repository root. From there
run the following in Bash with Python 3.8+ (measured with CPython 3.12).
The matrix replay only needs the standard library. Each command uses a
fresh output. A warning about unavailable columns is expected for reduced
three-column state files.

```bash
set -euo pipefail
s=studies/validation/references
v=TEvoX-validation
mkdir -p work
python3 -B "$s/dual.py" --replay "$v/dual" --output work/dual
cmp work/dual/results.tsv "$s/dual-results.tsv"
bash "$s/refit.sh" "$v" work/clean
python3 -B "$s/review.py" --bundle "$v" --output work/review
cmp work/review/review.tsv "$s/review.tsv"
cmp work/review/sensitivity.tsv "$s/sensitivity.tsv"
cmp work/dual/combined/tree.tree.nwk "$s/figures/flies.nwk"
cmp work/clean/combined/tree.tree.nwk "$v/clean/combined/tree.tree.nwk"
```

The [two-family fit](dual.md) starts with the alpha.8 evidence and removes
whole loci before fitting, including aliased labels. The archive retains
the original labels and sequences are not removed from the original graph.
See [review.tsv](review.tsv) for F (the segment is spanned), J (flanks
adjoin), ? (unknown) and ! (conflict). The initial empty_genomes column is
inherited from alpha.8. It is not the re-evaluated state. The 13 individual
target columns report the re-evaluation. The summary outgroup_form pools
observed F or J among the seven external species, ignoring ? and !. Read
the individual columns to detect conflict. A projected CDS overlap sums
both species. A dot in the evidence columns indicates unavailable data.

## Public data and full rerun

Use clean work directories for a full rerun. Prepare work/fly and the
merged annotation work/run/merged as in [alpha.7](../orthology/README.md).
The alpha.9 validation archive includes the alpha.8 candidate input tables
under a8gap for the polarity check. Versions used here were minimap2
2.30-r1287, NCBI BLAST+ 2.16.0, Bash, curl, gzip and sha256sum. Keep the
executables on PATH. No raw genomes, repeat libraries or alignment databases
are in the validation archive.

```bash
set -euo pipefail
s=studies/validation/references
v=TEvoX-validation
python3 -B "$s/assemblies.py" --fly work/fly --genomes work/genomes --download --output work/continuity.tsv
cmp work/continuity.tsv "$s/continuity.tsv"
bash "$s/remap.sh" work/genomes work/fly work/maps
python3 -B "$s/copies.py" --fly work/fly --genomes work/genomes --maps work/maps --output work/copies
bash "$s/polarity.sh" work/fly "$v" work/polarity
python3 -B "$s/dual.py" --replay "$v/dual" --output work/dual
python3 -B "$s/excluded.py" --fly work/fly --merged work/run/merged --dual work/dual --output work/excluded
bash "$s/refit.sh" work work/clean
```

Next run the [library replay](library.md) including annotation, context and
reference coverage. Then run the [Gypsy check](gypsy.md) and the commands
below. SHA-256 values and URLs are pinned in [assemblies.tsv](assemblies.tsv),
[polarity_inputs.tsv](polarity_inputs.tsv) and [library_files.tsv](library_files.tsv).
Check [polarity.md](polarity.md) for the distinction between the initial
external species and the three additional checks.

```bash
s=studies/validation/references
python3 -B "$s/expand.py" --genomes work/genomes \
    --annotation work/library/sources/30_fly_genomes/Annotations/TE_annotation --output work/expanded
python3 -B "$s/expand_pairs.py" --genomes work/genomes --pairs work/expanded \
    --library work/library/results/library.fa --output work/paired
python3 -B "$s/expand_back.py" --fly work/fly --merged work/run/merged \
    --anchors work/expanded --pairs work/paired --output work/back
python3 -B "$s/expand_check.py" --genomes work/genomes --fly work/fly --merged work/run/merged \
    --anchors work/expanded --pairs work/paired --output work/extra
python3 -B "$s/review.py" --bundle work --output work/review
cmp work/review/review.tsv "$s/review.tsv"
cmp work/review/sensitivity.tsv "$s/sensitivity.tsv"
```

### Assembly, copy and residual similarity checks

The ACGT run N50 splits each record at every non-ACGT base. This measures
continuity within the files used. The historical files had short scaffolds
filtered, whereas the four new assemblies retain all records. No BUSCO
completeness estimate is implied. See [command inputs](../../../docs/INPUTS.md)
for the reciprocal mapper. The copies check uses BLASTN for original
priority bodies and C103 in each corresponding newer genome. DUST is on,
word size 9, E ≤ 1e-8, identity ≥70%, query span ≥60%. Report hits outside
the mapped interval plus 50 kb on either side separately. When mapping is
ambiguous, report only total HSPs. RefSeq gene, exon and CDS overlaps use
unions of covered bases.

The exploratory residual similarity check uses 44,494 DNAREP1_DM and
8,091 TART_DV labelled intervals from the original merged six-genome BEDs.
For every retained positive state (annotated or projected), compare the
observed segment by BLASTN to this database with word size 11, E ≤ 1e-8,
identity ≥85% and query span ≥70%. Exclude the whole locus if either DUST
setting gives a match. This may discard other families sharing sequence.
The exclusion is a sensitivity check and does not establish synonymy.

### Additional 2025 annotation search

This exploratory search uses Gebert chromosome annotations. It selects
80–10,000 bp LINE, LTR, DNA, RC and SINE records with 200–600 bp of
uninterrupted sequence free of other TE annotations on each side. Require
a unique qualified primary on each flank (MAPQ 30–254, ≥60% query span,
≥75% identity, ≤35 bp terminal clipping), consistent order and orientation,
and exactly one partner with both projected boundaries within 40 bp in both
directions. The pair screen uses ≥70% global edit identity, then BLASTN
word size 9, DUST on, E ≤ 1e-8, ≥70% identity and ≥60% query span to the same
library record. Numeric annotation IDs are specific to each species.

Of 6,520 source records, 169 pairs passed reciprocity, 114 passed body
identity and two pairs shared library records. The historical overlap test
checks for at least half of the projected span covered by a labelled record.
129 pairs had at least one excluded-family overlap. The two library matches
were also checked by direct full and joined configurations in four
original noncarriers and against the historical body library (E ≤ 1e-6,
word size 7, ≥60% query span). Neither had a validated joined configuration.
The second search targets a preselected pair and is not an independent
test of tree accuracy. These candidates are never written into the graph.
