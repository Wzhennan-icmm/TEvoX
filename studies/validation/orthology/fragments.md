# TE fragment integration in the six-fly study

The preprocessor uses only annotation, repeat consensus coordinates and genome
sequence. It does not inspect a phylogeny, orthology calls or alignments. Apply
it before rebuilding the graph. No TE sequence is removed or filled in.

## Reproduction

Run from the checkout with Python 3.8 or later. Set `fly` to the directory
prepared by `studies/validation/real_tree/fly_inputs.py`, retaining `raw/`.
The converter validates the RepeatMasker archives against the pinned SHA-256
digests, then joins the original record ordinal to the BED identifier. It
checks contig, interval, strand, family and class before accepting each row.
It reads the two tar archives directly without extracting member paths.

```sh
fly=work/fly
work=$(mktemp -d)
python3 -B studies/validation/orthology/fly_fragments.py "$fly" "$work/metadata.tsv"
python3 -B scripts/tevox_fragments.py --manifest "$fly/genomes.tsv" \
  --metadata "$work/metadata.tsv" --output "$work/merged"
python3 -B tests/test_tevox_fragments.py
```

Use `$work/merged/genomes.tsv` for graph reconstruction with the original
whole-genome alignments. The output manifest references the original FASTAs
by absolute path, the new BED8 files by relative path and preserves the
manifest copy limits. `members.tsv` records every member, even singletons,
with its genomic and consensus coordinates, insertion ID, evidence status,
merged ID and group size. Match by `(genome_id, member_id)`. A merged ID
appends `.merged` to the leftmost original ID in genomic order. Use
`summary.json` for counts of joins and rejections of adjacent pairs.

## Generic inputs

The installed command is `tevox-fragments`. A genome manifest has named TSV
columns `genome_id`, `fasta`, `te_annotation` and optional `max_locus_copies`.
Each BED8 row provides contig, start, end, unique member ID, score, strand,
repeat name and class. Both genomic and consensus intervals are zero-based
and half-open. Consensus coordinates always increase in the repeat's own
orientation. The metadata TSV can include any subset of BED members. Omitted
members stay singletons and still block joins across them.

```tsv
genome_id	member_id	insertion_id	consensus_start	consensus_end	consensus_length	id_status
A	a	77	10	90	500	full
A	b	77	100	180	500	full
```

The optional `id_status` field defaults to `full`. Use `truncated` for
incomplete insertion identifiers and `missing` for unknown IDs. A missing
insertion ID can also be written as `.`. The latter rows remain singletons.
For a native RepeatMasker minus-strand hit, use its final repeat-position
column as the 1-based start and its middle position as the end. On either
strand, subtract one from the start and obtain consensus length by adding
the absolute remaining length to the end. The converter treats UCSC rmsk
genomic coordinates as BED and subtracts one from chromOut genomic starts.

## Conservative join rule

Two pieces must be adjacent on one contig and share an insertion ID, repeat
name, class, known strand and consensus length. A third overlapping or nested
BED annotation blocks the join. Each genomic and consensus piece must span
at least 20 bases. Neither genomic nor strand-oriented consensus coordinates
may overlap or reset. Each gap must be at most 100 bases, and the two gap
lengths must differ by at most 40. The intervening genomic sequence must
contain only A, C, G and T, in either case. Every adjacent pair in a longer
group must meet these conditions.

The four pinned UCSC rmsk tables contain only the digits 1 through 9 in the
ID column, with thousands of occurrences of one value on some contigs.
The converter marks these as `truncated`. For these rows both gaps must be
at most 40 bases. The consensus must either abut exactly or have a gap
within five bases of the genomic gap. Native chromOut IDs may also be reused
between local blocks. The algorithm never groups by ID alone. Close,
unannotated nested sequence or two adjacent complementary fragments from
different copies can still mislead it. The required controls include tandem
consensus resets, flipped strands, different IDs, overlapping or nested
annotations and intervening assembly gaps.

## Observed counts

| Assembly | Input pieces | Output intervals | Joins |
|---|---:|---:|---:|
| dm6 | 33,575 | 33,469 | 106 |
| droSim1 | 25,135 | 25,043 | 92 |
| droSec1 | 26,122 | 26,047 | 75 |
| droYak2 | 56,171 | 55,014 | 1,157 |
| droEre1 | 28,702 | 28,585 | 117 |
| droAna2 | 48,201 | 48,095 | 106 |
| Total | 217,906 | 216,253 | 1,653 |

All 217,906 members mapped exactly once. The output includes 214,613
singletons, 1,627 two-piece groups and 13 three-piece groups. Of the 1,640
joined groups, 398 used truncated identifiers and 1,242 used native IDs.
The family DNAREP1_DM accounts for 1,156 groups. The counts describe the
annotation change. They do not establish the biological accuracy of the
joins or their effect on a tree.

| File | SHA-256 |
|---|---|
| metadata.tsv | `d09d4a9741a9dfb4333bf4c875a447f2a9c1cfde4703d3a35636498aac8eb0d1` |
| merged/members.tsv | `9f247635cd449c12377cf905d7066d4f3be26f5013afa884dccda6a17aa56133` |
| merged/summary.json | `11319ceef0e22356de0118bab4d231dd6f14920ff8755435e6b0aba3e1442795` |
