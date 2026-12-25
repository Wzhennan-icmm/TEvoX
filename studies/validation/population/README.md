# Sample-aware TE span audit and nested Pao history

The [Chinese report](../../../docs/POPULATION.zh-CN.md) describes the fly
evidence and its limitations. Instructions for the individual analyses
are in [sample provenance](sample.md), [host competition](host.md),
[short reads](illumina.md), [copy history](pao.md), [S032538](extra.md) and [the analysis plan](design.md).
No module in this study writes a character to the phylogeny.

## Using tevox-mixture

Install with `make install`. Use Python 3.9+ and provide the complete
native FASTA, including unplaced sequences. For new alignments use minimap2
2.30 and a single-part index. Supply tab-separated tables with headers.

- `targets.tsv` has fields `id contig start end` for an assembled long allele.
  Coordinates are zero-based interbase cuts 100–1,000 bp apart. Use
  equivalent cuts in the two target duplications. At S033455 the cuts
  are 5916728 and 5916942 on NC_052530.2. This spans a 212 bp core plus
  a 2 bp duplication. To check an assembled short allele use `tevox-reads`.
- `samples.tsv` has fields `query sample molecule`. A query is a unique
  read ID. Use biological sample IDs, including one ID for an entire pool.
  The molecule column groups all subreads of a molecule within sample.
  Include movie ID as well as hole number when available. A sequencing
  lane, technical replicate or a reassembly does not create a new sample.
  Do not use separate groups for repeated measurements of a single molecule.

```bash
tevox-mixture --reference genome.fa --reads reads.fq.gz --preset map-pb \
  --targets targets.tsv --samples samples.tsv --output check
tevox-mixture --anchors check/anchors.tsv --paf more.paf.gz \
  --targets targets.tsv --samples more.tsv --output additional
```

Provide one input from reads, minimap2 PAF (`-x map-pb -c --eqx -N 10 -p 0.5`)
or named `--alignments` TSV as described in [long reads](../longreads/README.md).
Output paths must be new. Anchor building counts both orientations of the
selected exact 21-mers in two passes through the entire genome, in Python.
This can take minutes on large assemblies. Reuse `anchors.tsv` only for the
identical sequence and sites. Target coordinates and contig lengths are
checked. PAF alone cannot authenticate the reference sequence.

### Classifier and output

1. Use one high-quality primary alignment for both arms. Apply the
   [original span filters](../longreads/reads_design.md). Require two
   nonoverlapping 21-mers per side unique in the full reference, perfectly
   matched on the read 25–600 bases from each cut. `--min-words` can raise
   this minimum. `anchors.tsv` lists inclusive ranges of valid word starts.
2. LONG requires matching body and span. SHORT requires both measured
   distances within 25 bp of zero, at most 10% matched body and a single
   deletion within 10 bp of the expected length and start. A longer
   offset can set OFFSET_WARNING for a failed local check. Such a read
   cannot establish an allele. `equivalent` checks whether the main gap
   alone yields an identical excision under boundary sliding. It excludes
   other sequencing errors from that check. `pair_exact` and `exact24`
   require exact, contiguous central bases after this equivalent deletion.
3. Group by molecule or by both reference endpoints within 20 bp, transitively.
   Reject groups with inconsistent lengths or orientations. Count the
   highest-MAPQ eligible observation, breaking ties by query and coordinates.
   `observations.tsv` preserves each record. `counts.tsv` reports support
   within sample. Three representatives and both orientations are required
   for each supported length. MIXED_SPANS meets this criterion for both.
   Inadequately replicated competing evidence leads to REVIEW.
4. In `loci.tsv`, BETWEEN_SAMPLES requires independent sample labels with
   separate long-only and short-only support. REPEATED_MIXTURE means at
   least two labels with MIXED_SPANS. WITHIN_SAMPLE has one. When both
   spatial patterns are present BETWEEN_SAMPLES takes precedence and the
   counts remain available. A supported length is an observation. Absence
   of opposing reads does not prove fixation. All sample classifications
   require external inspection of competing loci and biological provenance.

These criteria are evaluated for short fly repeats and PacBio data. The
study provides no calibration for allele frequencies, single-individual
heterozygosity, or other platforms or body lengths.

## Reproduce the release

Unpack source and validation archives side by side. Run in the source
root using Bash, Python 3.9+, cmp, gzip and sha256sum. Pandoc is needed
only for the HTML rendering command.

```bash
s=studies/validation/population
v=../TEvoX-validation
bash "$s/replay.sh" "$v" replay23
python3 -B "$s/report.py" "$v" report23.html
r="$v/reads"
tevox-mixture --targets "$r/targets.tsv" --samples "$r/samples.tsv" \
  --anchors "$r/anchors.tsv" --alignments "$r/map.tsv.gz" --output example
cmp example/counts.tsv "$r/main/counts.tsv"
```

The offline replay verifies archived decision tables using measured
alignment operations, identity categories, observed counts, target
geometry and simulated controls. It does not re-download the original
reads, recalculate the genome index or re-extract nucleotides. Measured
outputs such as `bases/markers.tsv` are inputs to this replay. No natural
genome or full raw read is distributed in the validation archive.
`reads/association.tsv` includes one row per leave-one-read-out check.
The combined 2 kb statistic uses mismatch rates on covered positions
outside the central 30 bases. The label-independent column filter also
ensures both classes can contribute at every permutation. A separate
test in `host/contrast.tsv` uses positions defined by the assemblies.
Both approaches reuse the selected panel. Their p values are exploratory.

## Fresh measurement

For raw studies, use the references and checksums in `host/references.tsv`
and `pao/genomes.tsv`, the alpha.22 validation directory at
`../scratch/a22/TEvoX-validation`, and the per-module instructions above.
Use a Linux host with memfd, curl, vdb-dump 3.2.1, minimap2 2.30-r1287,
BLAST+ 2.16 and C++17. Raw access requires several GB each of RAM and
network transfers. An unavailable or incomplete run must be reported
separately. Use new directories for live output. Run the following commands
from the source root.

```bash
s=studies/validation/population
v=../TEvoX-validation
b=../scratch
n=new-measurement
mkdir -p "$n"/{bases-input,batch,reads}
for f in host pao sample; do ln -s "$(realpath "$v/$f")" "$n/$f"; done
cp "$v/reads/"{targets,samples}.tsv "$v/reads/map.tsv.gz" "$n/reads/"
ref="$b/a9/genomes/GCF_016746365.2_Prin_Dyak_Tai18E2_2.1.fa"
python3 -B scripts/tevox_mixture.py --reference "$ref" \
  --targets "$n/reads/targets.tsv" --samples "$n/reads/samples.tsv" \
  --alignments "$n/reads/map.tsv.gz" --output "$n/reads/main"
cp "$n/reads/main/anchors.tsv" "$n/reads/"
python3 -B "$s/links.py" live "$n" "$ref"
python3 -B "$s/resample.py" "$n/reads" "$b/a22/TEvoX-validation" "$n/bases-input"
python3 -B "$s/retype.py" live "$n" "$b" "$n/bases-input"
python3 -B "$s/retype.py" replay "$n" "$n/bases"
cp "$v/batch/"*.json "$v/batch/discovery_hashes.tsv.gz" "$n/batch/"
c++ -O3 -std=c++17 studies/validation/longreads/spot_filter.cpp -o "$n/pick"
for run in SRR15312079 SRR15323435 SRR15323436 SRR15323437; do
  python3 -B "$s/batch_live.py" "$n" "$b" "$n/pick" "$run"
done
python3 -B "$s/batch_score.py" "$n" "$n/batch"
mkdir "$n/extra-input"
python3 -B "$s/retarget.py" "$n" "$n/extra-input"
python3 -B "$s/retype.py" replicate "$n" "$b" "$n/extra-input"
python3 -B "$s/retype.py" repeat_score "$n" "$n/repeat_bases"
python3 -B "$s/controls.py" live "$n/controls"
python3 -B "$s/controls.py" holdout "$n/holdout"
```

`resample.py` is specific to the archived byte layout for SRR12277927.
It verifies the original chunk SHA-256 and exact clipped-spot digests.
The second study checks MD5 for the SRA READ, HOLE_NUMBER and both HQ
clipping columns. The ENA biological total and SRA total including
technical bases are reconciled separately. Hash overlap with the first
screen excludes duplicated selected records. The controls retain the
initial shifted-deletion diagnostic in `controls/before_offset.tsv`.
The fresh evaluation uses the updated classifier for both sets.

For the exploratory cross-platform markers, follow the live steps in
[the short-read guide](illumina.md) with the following output paths.
Use the new measurement folder above. The optional `--keep` argument
saves the preselected pairs for this check only. The archive contains
summaries of these pairs. The independent S032538 check uses the same
`extra-input` folder, as described in [the S032538 guide](extra.md).

```bash
mkdir "$n/illumina"
cp "$v/illumina/targets.tsv" "$n/illumina/"
c++ -std=c++17 -O3 "$s/illumina_picker.cpp" -lz -o "$n/pick-pairs"
python3 -B "$s/illumina_live.py" "$n/illumina" "$n/pick-pairs" "$ref" \
  --keep "$n/illumina_fragments.gz"
python3 -B "$s/cross.py" live "$n" "$ref" "$n/bases-input" "$n/extra-input" "$n/illumina_fragments.gz"
python3 -B "$s/cross.py" score "$n" "$n/bases"
```
