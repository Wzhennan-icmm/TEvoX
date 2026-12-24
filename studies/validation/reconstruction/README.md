# Orthology, assembly replication and fragment reconstruction

[中文结果](../../../docs/RECONSTRUCTION.zh-CN.md) · [Design](design.md) ·
[Component audit](alias.md) · [Fragment reconstruction](mosaic.md) ·
[Local background](micro.md) · [Independent flanking tests](empty.md)

## Offline replay

Use the matching source and validation packages, Bash, GNU sha256sum and
Python 3.8 or later. Use a new directory. Run commands from the source root.

```bash
s=studies/validation/reconstruction
v=../TEvoX-validation
bash "$s/replay.sh" "$v" work15-check
```

The manifest is checked first. This replays component decisions, synthetic
controls, interval projections, forward and return calls from PAFs, reciprocal
assembly transfers, TE decisions, local background ranks, intron classifications,
trees and the combined tables. Reference sequences, genome assemblies and
external TE libraries are omitted. Replay starts from stored sequence hashes,
site measurements, alignment records, GFF-derived features and control outputs.
It does not repeat external searches or re-align raw sequence. The post hoc
junction offsets are supplied in `splice/junction.tsv` for inspection. They do
not determine the tree or change any allele state.

## Installation and data

`make install` installs the three new commands. For fresh ancestral mapping,
build the C++17 helper with `make install-ancestor PREFIX="$HOME/.local"`
and include that bin directory on PATH. This experiment used minimap2
2.30-r1287 and BLAST+ 2.16.0. See [assemblies.tsv](assemblies.tsv) for
GenBank identifiers, BioSamples, URLs, and MD5 and SHA-256 checksums of
the three extra assemblies. The [dm6 RefSeq table](https://hgdownload.soe.ucsc.edu/goldenPath/dm6/database/ncbiRefSeq.txt.gz)
is versioned by SHA-256 in [public.sh](public.sh). If UCSC changes the
table, fetch the matching snapshot before comparing scores.

```bash
mkdir work15
w=work15
bash "$s/public.sh" "$w/genomes"
```

For fresh runs provide the same [original fly files](../real_tree/fly_inputs.md)
in `fly`, [other species](../references/polarity_inputs.tsv) in `outer` with
the same names as in alpha.14, and [four carrier assemblies and two GFFs](../references/assemblies.tsv)
in `refs`. The new mapping and tree comparison can use the inputs included
in this release. The separate repeat and arm workflows also need the
[alpha.14 study](../ancestor/README.md) inputs described in their own guides.

```bash
fly=work/fly
outer=work/outer
refs=work/genomes
bash "$s/alias_live.sh" "$outer" "$w/genomes/kikkawai.fa.gz" "$v/alias/alpha14.tsv" "$w/alias"
bash "$s/project.sh" "$v" "$w" canonical "$fly" "$outer" "$w/alias/assembly.fa.gz"
bash "$s/project.sh" "$v" "$w" new "$fly" "$outer" "$w/genomes"
tevox-concordance --left "elegans=$w/canonical/combined.tsv" --right "elegans2=$w/new/combined.tsv" \
    --fasta "elegans=$w/alias/assembly.fa.gz" --fasta "elegans2=$w/genomes/elegans2.fa.gz" --output "$w/concordance"
bash "$s/carriers.sh" "$v" "$w/carriers" "$fly" "$outer" "$refs"
python3 -B "$s/splice.py" prepare "$v" "$w" "$refs" "$fly" "$w/splice"
python3 -B "$s/splice.py" score "$w/splice" "$w/splice"
python3 -B "$s/controls.py" "$w/controls"
for dir in inputs trees alternate middle real evidence; do cp -R "$v/$dir" "$w/"; done
python3 -B "$s/compare.py" "$w" "$w/comparison"
```

The new `tevox-ancestor --unseen-targets` option uses the previous source
coordinates on an assembly absent from the selected stage. Any previous
target audit, including an explicit veto, disallows that mode. Use a
distinct label for each assembly and never relabel an audited target to
bypass a veto. The ordinary mode still needs the full prior audit.

`tevox-concordance` takes independently called, oriented TSVs with
`locus_id genome_id contig start end strand state` and optional mask.
Use forward genomic, zero-based half-open coordinates even on minus strands.
It extracts raw intervals with 2 kb each side from both genomes. The central
allele and proximal 64 bases on each side must contain only ACGT.
Both minimap2 asm10 EQX searches must show a unique primary crossing with
MAPQ 40–254, at least 900 exact bases in each outer kb, consistent geometry,
orientation and contig, and both ends within 5 bp. A second credible
crossing vetoes verification. `VERIFY` confirms a shared position and state,
not a second species. A missed, masked or incomplete case remains unresolved.

## Additional analyses

Run [empty.md](empty.md) in `$w/empty` and [mosaic.md](mosaic.md) in
`$w/mosaic`. Use their matching TE library, veto FASTA and original probes.
To reproduce the post hoc checks after assembly mapping, run the following
with `controls` pointing to the historical sequence veto FASTA.

```bash
python3 -B "$s/junction.py" "$w" "$fly" "$outer"
bash "$s/return_extra.sh" "$w/rescue" "$refs" "$w/empty"
python3 -B "$s/return_extra.py" "$w" "$w"
python3 -B "$s/extend.py" "$w" "$fly" "$outer" "$w/genomes" "$w/extra"
tevox-mosaic --alleles "$w/extra/alleles.tsv" --library "$w/mosaic/raw/library.fa" \
    --exclude-refs "$w/mosaic/raw/exclude.txt" --controls "$controls" --output "$w/extended"
bash "$s/micro_live.sh" "$w/mosaic/raw" "$w/carriers/markers.tsv" "$fly/dm6.fa" "$w/micro"
```

The supplemental RefSeq check uses adjacent exons belonging to one
transcript. A join must be at least 30 bases inside a continuous dm6 exon.
Both GCF carrier assemblies must have an intron within 5 bp of each end,
a GT–AG, GC–AG or AT–AC pair, and at least 56/74 matches after removing
that intron and allowing a shift of up to five bases. This flags a
possible alternative origin. It neither verifies RNA expression nor
excludes ancient TE-derived introns. For U000824, the oriented donor
and acceptor are both shifted by −3 from the template projection in
both GCF assemblies. The external check uses that common offset and
reports all shifts from −5 to 5. It uses the dm6 projection in each
target, so exact spans can differ from the multi-source medians.
