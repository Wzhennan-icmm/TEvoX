# External pair checks for v2

## Arabidopsis reproduction

The [paired report](external_v2_arabidopsis.json) compares Nyl-7 and Sq-1
on the five nuclear chromosomes of each assembly. No independently labelled
correspondence set was available for this pair. The 46 changed decisions
among 48,010 annotation fragments describe behaviour. They cannot establish
improved accuracy. Of 634 legacy empty calls, two became unresolved due to
dispersed insertions and one due to excessive target residue.

Both FASTAs and both raw EDTA annotations matched the SHA-256 values in
the [pinned download manifest](results/sources/2b8f249312af-arabidopsis_2025_downloads.json).
The [source workflow](../published-genomes-v05/README.md) documents the
five-chromosome filter and annotation normalization. Use its ten explicit TE
features, the lowercase `classification` attribute and
`--family-policy classification`. The core comparison uses no gene prior.
Both normalized BED8 files, both uncompressed FASTAs and the exact PAF
matched the archived run hashes. The alignment used minimap2 2.30-r1287,
with three threads for this reproduction. The supplied PAF converter
rechecked the path against both FASTAs.

```sh
# Run in a new directory containing the prepared FASTA and BED8 pairs.
# REPO points to the TEvoX checkout with a built executable.
minimap2 -x asm10 -c --eqx --secondary=no -t 3 -I6G -K250m sq1.fa nyl7.fa > align.paf
PYTHONPATH="$REPO/studies/published-genomes-v05" python3 -c \
  'import paf_exact as p; print(p.convert("align.paf", "align.eqx.paf", p.Fasta("nyl7.fa"), p.Fasta("sq1.fa")))'
for mode in legacy v2; do
  "$REPO/tevox" pair --inference "$mode" --gzip-output --output "$mode" \
    --genome-a nyl7 --fasta-a nyl7.fa --te-a nyl7.bed \
    --genome-b sq1 --fasta-b sq1.fa --te-b sq1.bed --paf align.eqx.paf
  python3 "$REPO/tests/validate_schema.py" "$mode"
done
python3 "$REPO/studies/validation/check_evidence_contract.py" legacy v2 --output contracts.json
python3 "$REPO/studies/validation/external_v2.py" --arabidopsis legacy v2 --output paired.json
```

Both complete schema validations and both streaming checks passed on
40,017 observations per mode. Of the 17 legacy compressed tables, 16
matched the [historical output hashes](results/cohort/arabidopsis/complete.json)
directly. The evidence table also matched after replacing the absolute
alignment path with the archived value in memory and recompressing
with `gzip -1 -n -c`. The original outputs were left intact.
The run JSON contains absolute paths, so its file digest varies by directory.

## Independent labels and availability

For the full human and mouse pairs, prepare the original normalized inputs
and exact PAF using the published-genome workflow. Run both modes on these
same inputs. Keep each input at the path recorded in its run JSON. Then use
the following command, omitting either pair if unavailable.

```sh
python3 studies/validation/external_v2.py \
  --human human/legacy/tevox human/v2/tevox \
  --mouse mouse/legacy/tevox mouse/v2/tevox --output external.json
python3 studies/validation/external_v2_test.py
```

The verifier checks the frozen labels, both assemblies and annotations,
alignment bytes, paired settings, table schema and row count before invoking
the existing [GIAB and PCR evaluators](README.md). A cropped or realigned
window study cannot substitute for those full-prefix checks. GIAB contains
42 selected positives and supports recall only. The 10 mouse PCR labels
are a small state control. Neither set establishes candidate membership.

DataCite confirmed the [wheat record](https://doi.org/10.57745/RCTOQM),
but the repository API returned HTTP 503 during this check. The
[maize Dryad listing](https://datadryad.org/api/v2/versions/265581/files)
reported nine files including computational TE calls and AnchorWave
alignments. These metadata checks supplied no independent experimental
labels. Neither archive was used in the comparison.
