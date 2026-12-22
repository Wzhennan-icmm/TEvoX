# Reproduce the real-data tree comparison

See [protocol](design.md), [fixed estimators](estimator.md), [secondary comparison](adjacent.md),
[published references and scoring](reference.md), [fly inputs](fly_inputs.md),
[simulation controls](stress.md) and [findings](../../../docs/REAL_PHYLOGENY.zh-CN.md).
Run these Bash commands at the repository root. Use **fresh** output directories.
Only the download caches may contain data from a previous run. The alignment
driver reuses existing PAFs to resume interrupted panels, so never place PAFs
from a different command or genome in those directories.

The study used Linux x86-64, Python 3.12, NumPy 2.3.5, py2bit 1.0.2,
curl, minimap2 2.30-r1287 and TEvoX. Allow at least 25 GB of free disk
and extra RAM for the genome-wide fly graph. Python dependencies beyond
the standard library are needed only for this experiment. NumPy decodes
2bit sequences and runs the sensitivity checks. The independent py2bit
check is optional.

## Quick replay using the companion data archive

Extract the validation archive, then use the directory that contains
`even`, `odd` and `flies` as the data argument. Only Python is required
for the tree and score replay. Each run checks the state digest, all
reported output file digests and the independent topology scores. The
original runs used CPython 3.12.14 on Linux. Add `--partition even` for
just the held-out primate data.

```bash
python3 -B studies/validation/real_tree/replay.py \
    --data TEvoX-validation --output work/replay
```

## Obtain the exact source data

```bash
set -euo pipefail
study=studies/validation/real_tree
work="$PWD/work"
mm=$(command -v minimap2)
"$mm" --version
make -j2
mkdir -p "$work"
python3 "$study/primates.py" --data "$work/data" --output "$work/panels"
python3 "$study/check_intervals.py" --data "$work/data" --panels "$work/panels"
python3 "$study/fly_inputs.py" "$work/fly"
```

UCSC URLs and SHA-256 values are in [the primate manifest](results/primate_sources.json)
and [the fly manifest](results/fly_sources.json). The primate downloader verifies
the entire raw file set including cached data and compares all coordinates,
sequence hashes and BED hashes against [the extraction record](results/regions.json).
The extraction restores ambiguous blocks and uppercases sequence.
For each nonhuman sample the highest-scoring passing UCSC chain must
span the human anchor with score at least 1,000,000. The closest aligned
base must be within 100 kb of the anchor. The 5 Mb window is shifted into
bounds when necessary. It is extracted in the assembly's own direction.
Annotations must lie wholly in the interval. BED column 7 contains
RepeatMasker class/family, column 8 contains class. Window names tag the
human anchor, including on assemblies with rearranged chromosomes.

## Reconstruct joint loci

To reproduce the original baseline from a Git checkout, build commit
`417561be98654d8f9ea39bcd0e17d8f44aa9b870` in a separate directory.
The alpha.5 source archive can run both estimators without an older checkout.
In that case set `base="$PWD"` and omit the next four commands. The baseline
uses the default method of the specified script.

```bash
base="$work/alpha4"
mkdir "$base"
git archive 417561be98654d8f9ea39bcd0e17d8f44aa9b870 | tar -xf - -C "$base"
make -C "$base" -j2
```

```bash
odd=( "$work"/panels/chr{1,3,5,7,9,11,13,15,17,19} )
even=( "$work"/panels/chr{2,4,6,8,10,12,14,16,18,20} )
python3 "$study/run_panel.py" "${odd[@]}" "${even[@]}" \\
    --minimap2 "$mm" --tevox "$base/tevox" --jobs 2
python3 "$study/run_panel.py" "$work/fly" \\
    --minimap2 "$mm" --tevox "$PWD/tevox" --jobs 2
```

Each run takes one manifest and one set of all pairwise, primary EQX PAFs.
The alignment order follows the manifest. The two directions of one PAF
are views of the same evidence. Native files include the retained
`states.tsv.gz`, engine log, run record and hashes. Large intermediate
graph tables are temporary. The fly graph uses the lower-memory alpha.5
reader. Both tree estimators receive exactly the same state table in each
comparison. The chromosome windows are aligned independently and sorted in
ascending order for pooling. The pooling script requires nonoverlap in
all seven assemblies, preserves the distinct FASTA contig names, and
prefixes each locus ID by panel. Do not concatenate generic graph results.

## Infer, resample and score

```bash
options=( --baseline "$base/scripts/tevox_tree.py" --candidate scripts/tevox_tree.py )
for i in {1..20}; do
    python3 "$study/compare.py" "$work/panels/chr$i" --group primates \\
        --output "$work/dev-$i" "${options[@]}"
done
python3 "$study/compare.py" "${odd[@]}" --group primates --output "$work/odd" "${options[@]}"
python3 "$study/compare.py" "${even[@]}" --group primates --output "$work/even" "${options[@]}"
python3 "$study/compare.py" "$work/fly" --group flies --output "$work/flies" "${options[@]}"
python3 "$study/sensitivity.py" "$work"/dev-{1..20} "$work"/{odd,even,flies}
python3 "$study/adjacent.py" --group primates "$work"/dev-{1..20} "$work"/{odd,even}
python3 "$study/adjacent.py" --group flies "$work/flies"
python3 "$study/collect.py" --primates "$work" --flies "$work/flies" --output "$work/results"
for panel in odd even flies; do
    python3 "$study/local_votes.py" "$work/$panel" --output "$work/results/$panel/local_votes.tsv"
done
diff -u "$study/results/comparison/topologies.tsv" "$work/results/topologies.tsv"
```

The directory prefix `dev-` labels a single region in these commands.
Only odd chromosomes are development data. The baseline and candidate
must agree on SHA-256 for the matrix, exclusions, pair statistics and
distance matrix. Input gzip headers, binary hashes and paths may depend
on the run. Compare the post-filter matrix and topology results. The
independent scorer receives the reference only after inference. A missing
tree with inadequate overlap is scored as unresolved on the actual tips.
An inference failure aborts the comparison.

Sensitivity checks use the same filtered matrices. They repeat the locus
bootstrap with a different seed (41), 2,000 independent multinomial draws
with pattern bins ordered by first locus, and no per-replicate support
threshold. They run on the three main datasets and on individual windows
with an original support between 60% and 80% inclusive in either method.
For the pooled primate panels, a second check resamples whole 5 Mb windows
ten at a time with replacement. Each statistic is the fraction of draws
containing that eligible split. No check overwrites the primary result.
A split absent from all draws is omitted from the support map.

## Local evidence after seeing the unresolved fly tree

The supplementary `local_votes.py` check recomputes votes directly from the
filtered matrix, verifies every original count, and resamples all loci
2,000 times with seed 41. The local percentage counts recovery of the
original unique winner with at least three votes over all resamples.
No reference enters vote counting. A column records whether each local
winner agrees with the published tree. This post hoc check is reported
for all three datasets. It cannot resolve an unsupported branch in any
whole tree, and these local matches do not contribute to its score.
