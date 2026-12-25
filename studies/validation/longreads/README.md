# Raw reads and short nested repeats

The [Chinese report](../../../docs/LONGREADS.zh-CN.md) separates a read
supporting a native assembly, a conserved orthologous junction, and an
insertion shared by two species. This study does not write tree states.

## Installed command

Use `make install` and an unused output path. For direct mapping add minimap2
2.30 to PATH. A tab-separated target table starts with `id contig start end`
as four columns. Use zero-based interbase coordinates in ascending order on
the native contig. Use the same cut twice to assay a short junction. For a
long allele place cuts at equivalent positions in the two target-site
duplications. This study cuts each two-base duplication in the middle, so
a 212 bp core has a 214 bp expected span. Do not use an isolated copy as
the reference.

```bash
tevox-reads --targets targets.tsv --reference assembly.fa --reads sample.fastq.gz \
    --preset map-pb --threads 4 --output support
minimap2 -x map-pb -c --eqx -N 10 -p 0.5 assembly.fa sample.fastq.gz > native.paf
tevox-reads --targets targets.tsv --paf native.paf --output from-paf
```

Use a single-part whole-genome index to preserve competition and MAPQ.
PAF requires the primary/secondary tag and explicit =, X, I, D operations.
An alternative input is `--alignments` with named columns as in the archived
`reads/*/map.tsv.gz`. Provide `--molecules` with columns `query molecule` when
source IDs exist. Without it the program strips the final /ccs or /start_end
in standard PacBio names and otherwise uses the query name. Use unique
query names across files. Mapping presets map-ont and map-hifi are also
accepted. Thresholds were evaluated on these PacBio data and short inserts
around 212 bp, not calibrated for general structural variant genotyping.

- `alignments.tsv` retains each placement covering both target coordinates,
  including failures. No joining across reads. `observed` is the interval
  measured on the read, correcting for any missing terminal reference
  positions. `wide_span` measures it again 24 bases farther out on each
  side and subtracts 48. Both must agree with the native interval under
  the tolerance in [the sampling design](reads_design.md). At a short
  junction a wider distance over 100 bp flags an opposing length. At a
  long allele a wider distance within 25 bp of zero does the same.
- `representatives.tsv` groups concordant spans by supplied molecule and
  by endpoints within 20 bp on **both** sides, with transitive merging.
  Prefer higher MAPQ, then lexical query name and lower coordinates.
- `summary.tsv` reports passing spans, deduplicated representatives
  (`independent`, a proxy only), strands, opposing molecule labels and
  unresolved spans. DISCORDANT overrides SUPPORTED. SPAN_ONLY lacks
  replication or strand diversity. NO_SUPPORT is unknown. A missing
  projected site does not enter the assay. Supply the molecule table
  or use the full replay below to reproduce the study's group labels.

## Offline replay

From the extracted source root, with the validation archive unpacked
beside it, run the following using Bash, Python 3.9+, cmp, gzip and
sha256sum. The last command additionally requires Pandoc.

```bash
s=studies/validation/longreads
v=../TEvoX-validation
bash "$s/replay.sh" "$v" check22
python3 -B "$s/report.py" "$v" longreads.html
```

The replay checks file hashes and recomputes decisions from saved
measurements. It does not fetch genomes or SRA objects, realign reads
or reconstruct their original sequences. The validation bundle includes
the following.

- [Family reconstruction](family.md), [Pao nesting](nest.md),
  [orthology and background](orth.md) and [run provenance](runs.md).
  Each section has its own inputs and scope. `focus.tsv` joins all 42
  queries, of which 37 passed the preconditions for projection. A dot in a read column means no measurement. `projected` is the
  initial assembly state. `exact_short` also requires the same target
  word and four precise arm placements. `exact_long` excludes same-species
  reassemblies. The family search uses the exclusions and alias assignments
  inherited from alpha.20 and alpha.21.
- `reads/status.tsv`, per-run sampled counts, chunk hashes, selected spot
  hashes, the number and digest of all PAF rows, and the subset covering
  any native target. Read IDs encode spot, hole or NAME, clip offset and
  prefilter hit. Scoring tests all sites covered, irrespective of that hit.
  `evidence.tsv` contains all 36 assayed site/run pairs. Unavailable
  SRR12282725 has a target table only. Its missing data are not negative.
- Post hoc diagnostics in `tips.tsv` count exact two-base words at every
  cut simultaneously, and separately count gap-free 24 bp windows at all
  cuts in a single read. `strong` requires MAPQ ≥50, per-side coverage
  ≥350/400, ≥75/100 proximal matches, missing endpoints ≤2 and wider-span
  error ≤max(10 bp,15%). `positions.tsv` counts exact matches per reference
  position. `disagreements.tsv` records the largest nearby length change.
  `zmw.tsv` varies Sequel clustering and `isolated_*` repeats diagnostics
  after dropping all multi-record groups in the most aggressive test.
- `assay/metrics.tsv` uses synthetic assemblies with 30 replicates per
  scenario, six reads with both orientations, nominal 4% deletion,
  5% insertion and 3% substitution probabilities. Rerun from seed 220381
  with `python3 -B "$s/assay.py" live controls-new` using minimap2 2.30.
  The simulator is a diagnostic for known failure modes.

## Fresh measurement of reads

Use Linux, Python 3.9+ with memfd, curl, a C++17 compiler, NCBI
vdb-dump 3.2.1 and minimap2 2.30-r1287. Provide the assemblies listed
in `orth/references.tsv` in the same local layout. Each run requires
several GB of public data and RAM. Match each NCBI SRA object to the
accession and metadata in the bundle. Use an empty output directory.

```bash
s=studies/validation/longreads
b=../scratch
v=../TEvoX-validation
new=measurements
mkdir "$new"
for sub in metadata runs orth family; do ln -s "$(realpath "$v/$sub")" "$new/$sub"; done
c++ -O3 -std=c++17 "$s/spot_filter.cpp" -o "$new/pick"
runs=(SRR12277927 SRR10523781)
for run in "${runs[@]}"; do
    python3 -B "$s/read_live.py" "$b" "$v" "$new/reads" "$new/pick" "$run"
done
python3 -B "$s/read_score.py" "$new" "$new/reads" "${runs[@]}"
for step in tips lengths; do
    python3 -B "$s/$step.py" "$new/reads" "$new/reads" "${runs[@]}"
done
python3 -B "$s/zmw.py" "$new/reads" "$new/reads"
python3 -B "$s/isolated.py" "$new/reads" "$new/reads"
python3 -B "$s/joint.py" "$new"
```

The RS II reader requests selected byte ranges of the SRA archive,
then uses the official VDB decoder for the fixed spot range. It validates
HTTP 206 and the extent of each block and records SHA-256 digests.
No whole-object MD5 is claimed for partial archives. The Sequel object
is checked against its entire MD5. This extractor is specific to the
listed archive layout. Truncated ranges, changed archives, missing
columns or incomplete spot counts require review. SRR12282725 can be
included in the fresh run list if the source becomes available.
