# Distant projections and grouped outgroups

Read the [Chinese results](../../../docs/OUTGROUPS.zh-CN.md) and
[analysis plan](design.md). This validation uses the original five ingroup
assemblies, seven outgroups, 1,733 short indels, 17 longer indels and a
separate set of 49 TE loci. All seven external samples remain real genomes
in the evidence tables. Only the ingroup is reconstructed. Neither the
outgroup topology nor branch lengths are estimated.

## Reproduce a result

Run from the source root with the validation folder beside it, using new
output paths. The Python commands need only the standard library for this
replay. The release was checked with Python 3.12.14. The installed commands
`tevox-locate`, `tevox-reciprocal` and `tevox-joint` correspond to the three
Python scripts. To replay the most conservative two-group result directly:

```bash
set -eu
v=../TEvoX-validation
p="$v/study/both_strict"
s=studies/validation/outgroups
mkdir -p work
python3 -B scripts/tevox_joint.py --mode indel --matrix "$p/matrix.tsv" \
    --positions "$p/positions.tsv" --outgroups "$p/outgroups.tsv" \
    --drops "$p/drops.tsv" --output work/strict
diff -qr "$v/study/fits/both_strict" work/strict
python3 -B "$s/study.py" --replay "$v/study" --output work/refit
diff -qr "$v/study/fits" work/refit/fits
```

The full offline check below verifies the SHA-256 manifest, rebuilds all
inputs and fits from the call tables, checks external forward and return
alignments, leave-one-genome-out calls, single-outgroup controls and three
simulated panels. It requires Bash, awk, diff and sha256sum. It reuses
TE-only projections. To regenerate those from assemblies use [TE assays](te_validation.md).
Only the first three columns of merged masks are in the archive. The TE
assay needs the original labelled BED file.

```bash
bash "$s/replay.sh" "$v" work/full
```

See [localization](locate.md), [holdout design and performance](blind.md)
and [the corrected baseline](blind_corrected.md). Input assemblies, annotations,
historical combined TE tables and external PAFs follow the [alpha.10
protocol](../ancient/README.md). Original sequences and third-party
libraries are not included. The seven targets have assembly hashes in
`te/panel/inputs.tsv`. Scripts in this folder are study-specific. Production
inference in `scripts/tevox_joint.py` does not read the reference relationships.

## Work with other samples

**Prepare alleles.** Use an uncompressed TSV with `locus_id genome_id contig
start end strand` as separate columns, plus optional `mask` where only a
literal dot passes. Use one row per observed genome and locus, 0-based
half-open positions and a common orientation (+ or -). Start and end are
equal for a joined allele (J). A full allele (F) spans at least 10 bp.
Each locus needs both geometries in the templates. For the end-to-end
commands use IDs beginning with an ASCII letter or digit and containing only
letters, digits, dots, underscores and hyphens. Make each query name
`locus_id.genome_id` unambiguous. Extract 1,200 bp on each side of the
interval plus its body and reverse complement negative templates. In FASTA
mode the command does this automatically and saves an extraction log,
alignment logs and PAFs. Provide one `--source` per template genome and
one `--target` per outgroup. The default k15/w9 run is supplemented by
k11/w5 for each target named with `--sensitive`. Both seed runs address the
same genome. In PAF mode keep competing hits and use minimap2 `-c --eqx`.

```bash
python3 scripts/tevox_locate.py --templates loci.tsv \
    --source A=A.fa --source B=B.fa --source C=C.fa \
    --target X=X.fa.gz --target Y=Y.fa --target Z=Z.fa --sensitive Z \
    --mask Z=Z.bed --threads 2 --output work/located
python3 scripts/tevox_reciprocal.py --templates loci.tsv --calls work/located/calls.tsv \
    --fasta A=A.fa --fasta B=B.fa --fasta C=C.fa \
    --fasta X=X.fa.gz --fasta Y=Y.fa --fasta Z=Z.fa --output work/verified
python3 scripts/tevox_joint.py --mode indel --templates loci.tsv \
    --calls work/verified/calls.tsv --outgroups groups.tsv --output work/rooted
```


The baseline extraction example is in [locate.md](locate.md).

**Project and verify.** The example uses the archive's full set of PAFs.
For new data, pass one or more `--paf target=file` and optional
`--mask target=bed` arguments. Repeated seed runs are checked for
agreement and never add genomes. Distal evidence is the default. Local
mode is available with `--allow-local` for diagnostics.

```bash
b="$v/baseline"
bash "$s/locate.sh" "$b" "$v/masks/droAna2.bed" work/projections
# Return disjoint windows from every locally accepted candidate.
python3 -B scripts/tevox_reciprocal.py --templates "$b/short/calls.tsv" \
    --templates "$b/indels/calls.tsv" --calls work/projections/locate/calls.tsv \
    --replay "$v/reciprocal" --output work/returned
# Use the exact intersection with the distal acceptance table.
awk 'NR==FNR {if (FNR>1) seen[$0]=1; next} FNR==1 || ($0 in seen)' \
    work/returned/calls.tsv work/projections/locate-distal/calls.tsv > work/both.tsv
awk 'NR==1 || $1 ~ /^S/' work/both.tsv > work/short.tsv
python3 -B scripts/tevox_joint.py --mode indel --templates "$b/short/calls.tsv" \
    --calls work/short.tsv --outgroups "$s/groups.tsv" \
    --drops "$v/study/both_checks/drops.tsv" --output work/joint
diff -qr "$v/study/fits/both_checks" work/joint
```

For a fresh run, send the distal `calls.tsv` directly to
`tevox-reciprocal`. Supply one `--fasta genome=path` per source and target
instead of `--replay` (minimap2 required). Use `--jobs 2` to process two
reference assemblies concurrently. For example, with the historical
assemblies in their original folders and a Bash shell:

```bash
fly=work/fly
outer=work/polarity
fasta=()
for g in dm6 droAna2 droEre1 droSec1 droSim1 droYak2; do
    fasta+=(--fasta "$g=$fly/$g.fa")
done
for g in biarmipes elegans eugracilis ficusphila suzukii takahashii; do
    fasta+=(--fasta "$g=$outer/$g.fa.gz")
done
python3 -B scripts/tevox_reciprocal.py --templates "$b/short/calls.tsv" \
    --templates "$b/indels/calls.tsv" --calls work/projections/locate-distal/calls.tsv \
    "${fasta[@]}" --jobs 2 --output work/returned_distal
```

Each window spans 1.4–5.4 kb from an allele end and must have <10% N.
The default forward flanks lie inside 1.4 kb. Longer custom queries may
overlap these windows. Require 200 alignment columns, ≥60% matching
columns, MAPQ 30–254, correct orientation and order, and predicted
offset within 1 kb. The best local segment is used. A competitor with
≥85% of its matching bases in another orientation, contig or more than
4 kb away makes the side ambiguous. Close fragments are treated as one
neighborhood. At least two source genomes must pass on both sides.
A clear discordance in any source vetoes the return. Failure to map
can reflect divergence. A discordance can reflect local rearrangement.
Neither outcome proves a different allele. Replay requires the exact
query index and reference-specific PAFs from one run.

**Joint input.** Provide a two-column TSV `genome_id group_id` listing all
outgroups. Correlated samples can be grouped. Keep groups fixed before
inference. In direct indel mode the source panel and external calls must
have matching locus IDs, with distinct genomes. Each other genome in the
source panel is an ingroup. Select one study panel at a time. Do not mix
untyped variants with TE loci.

In matrix mode, provide these headered, uncompressed TSVs in the given order.

| Option | Columns | Meaning |
|---|---|---|
| `--matrix` | `locus_id` then genome IDs | one character per row, 0, 1 or ? for unknown |
| `--positions` | `locus_id genome_id contig start end` | one location per observed cell, including external states and joins |
| `--families` | `locus_id family` | curated family per locus, mandatory for `--mode insertion` only |
| `--drops` | `locus_id drop_id` | optional deletion sets, one membership per line |

Indels use 0 for the join and 1 for a homologous long allele. TE insertion
mode needs a validated empty site for 0. Empty-site alignments can have a
small residual gap, so state is read from the matrix. A homologous outer
body can veto a gain. Independently validate TE identity and group aliases
before use. Names are uppercased and common internal/LTR suffixes removed.
An absent annotation never suffices for a 0.

**Interpretation.** All observed external states must agree across at
least `--min-groups 2` sampling groups. Internal disagreement also vetoes.
The indel model flips a long ancestral state to encode a derived loss.
The insertion model only considers gains. A pattern needs ≥2 derived
carriers and ≥1 observed ancestral ingroup sample. The exact search covers
3–7 ingroup genomes. A character scores at most once per compatible tree.
Only characters assignable to the same single edge in every optimum can
support a branch. Resample by locus and transitive blocks within
`--block-bp 50000` in any genome, including observed outgroups. TE mode
also resamples whole families. A successful draw requires three uniquely
placed votes with bootstrap multiplicity. For the original data require
three distinct IDs, three blocks and for TE three families. Each bootstrap
must reach `--min-support 70` percent (`--bootstrap 2000 --seed 41`).
Removing each outgroup group, supplied deletion set or TE family must
leave ≥3 unique supporting loci. Outgroup deletion repeats polarization
from scratch and may reinstate formerly conflicting loci. The quorum is
never relaxed, so two sampled groups alone cannot pass a two-group
deletion test. Missing or weak evidence yields polytomies.

Read `ingroup.nwk` and `ingroup.svg` for retained branches and block
percentages, `summary.json` for parameters and all deletion results,
`matrix.tsv` for raw states, `loci.tsv` for filtering, ancestral votes,
derived patterns in sorted ingroup order and assignments, `groups.tsv`
for overlapping counts by sampling group, and `clades.tsv` for every
branch, including failed gates. A bootstrap percentage is conditional on
the available characters and model. It is not the probability of a tree.
