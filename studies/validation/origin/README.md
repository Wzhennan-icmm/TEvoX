# Short TE fragments and intron gain or loss

[中文结果](../../../docs/ORIGIN.zh-CN.md) · [Design](design.md) ·
[Family search](ultra.md) · [Splice evidence](splice.md) ·
[Dispersed copies](copies.md)

## Offline replay

Extract the matching source and validation packages side by side. Run from
the source root with Bash, GNU sha256sum, cmp, find and Python 3.9+.

```bash
s=studies/validation/origin
v=../TEvoX-validation
bash "$s/replay.sh" "$v" work16-check
```

The output directory must be new. The script verifies the manifest, replays
the family rankings, coding classifications, transcript cross-checks,
conditioned histories, copy decisions and merged reports, and compares the
generated tables byte for byte. It starts from derived windows, search
scores, randomization counts, hit features and alpha.15 positions. It does
not realign a genome, regenerate permutations or download data. The
validation archive contains no full genomes, transcriptomes or TE libraries.

## Installed commands

Use Python 3.8+ for the commands. `make install` includes both scripts
and the modules needed to replay results. To enable new searches, build
the C++17 scanner as well.

```bash
make install-ultrashort PREFIX="$HOME/.local"
export PATH="$HOME/.local/bin:$PATH"
tevox-ultrashort --replay "$v/ultra/real" --output reviewed
tevox-origin --panel "$v/panel.tsv" --groups "$v/base/groups.tsv" \
  --ultrashort reviewed --output origin
diff -qr "$v/joint" origin
```

For fresh family screening use the [ultrashort protocol](ultra.md).
Pass the complete joint profile panel. `tevox-origin` recomputes
the ranks from features.tsv, checks the exact set of IDs, and rejects
benchmark-only single profiles. It trusts your evidence tables and the
provenance of the input search. Keep the reference, host and historical
exclusion sets identical between searches.

The groups file maps genome_id to group_id. Aggregate related species
and alternate assemblies into one sampling group. Use one row per locus
in the panel. All set-valued fields contain comma-separated IDs, or
a dot for no observations. A dot never indicates confirmed absence.

| Column | Meaning |
|---|---|
| locus_id | Stable ID shared by the family search and both mapping methods |
| target | LONG if both focal species have the longer allele, SHORT for reverse-polarity controls |
| projection_J, arm_J | Outgroup IDs with a verified join from two methods respectively |
| projection_F, arm_F | Outgroup IDs with a long allele from the same methods |
| conflict, history_veto | 0 or 1 for an unresolved mapping conflict and a previous exclusion |
| splice | RNA_CDS, MODEL_CDS, CHECK, UNASSESSED, or SCREENED_CLEAR for a separately documented negative assessment |
| outside_introns | Outgroup IDs with the same annotated coding junction and phase |
| copies | DISPERSED_REVIEW, EXCLUDED, INCOMPLETE_SOURCE, INSUFFICIENT_COPIES or UNASSESSED |

Only joins corroborated at the same genome are pooled into groups.
An opposing long state or conflict blocks insertion review. A candidate
must have two such groups, a long focal state, an eligible family, a
separate dispersed-copy lead, a cleared splice assessment, no external
intron and no veto. No annotation is UNASSESSED. It cannot be converted
to SCREENED_CLEAR just because a matching transcript was unavailable.
The fly study never uses SCREENED_CLEAR. Splice and homology evidence
can coexist. The report preserves both even if a veto overrides them.
A reference column stores the best search result even if the hit failed.
Check family_check, disposition and flags together. INSERTION_REVIEW
is a manual review queue, never an automatic tree character.

## Fresh data and derived panels

Use the unmodified [alpha.15 measurements](../reconstruction/README.md)
for historical localization, `$old` for that study's fresh working
directory, `$v15` for its validation bundle, `$fly` for the six original
genomes and BED files, `$refs` for alternate carrier assemblies and GFFs,
and `$outer` for the original additional species. The fresh run also
requires BLAST+ 2.16.0, curl, md5sum, gzip and a C++17 compiler.
The three new external taxa in base/groups.tsv have protein models only.
The previous grouping combines elegans with rhopaloa and biarmipes with
suzukii. base/long.tsv and markers.tsv are the alpha.15 integrated tables.

```bash
s=studies/validation/origin
w=work16
mkdir "$w"
make ultrashort-scan
export PATH="$PWD/build:$PATH"
bash "$s/fetch.sh" "$w/models"
(cd "$w/models" && sha256sum -c "../../$s/models.sha256")
python3 -B "$s/protein.py" prepare "$w/models" "$v/base" "$w/protein"
python3 -B "$s/protein.py" score "$w/protein" "$w/protein"
python3 -B "$s/splice16.py" prepare "$old" "$refs" "$fly" "$outer" "$w/splice"
python3 -B "$s/splice16.py" score "$w/splice" "$w/splice"
python3 -B "$s/splice_models.py" prepare "$refs" "$w/protein" "$w/splice"
python3 -B "$s/splice_models.py" score "$w/splice" "$w/protein" "$w/splice"
python3 -B "$s/history.py" "$w/protein" "$w/splice" "$w/protein"
lib="$old/mosaic/raw"
bash "$s/recut.sh" "$w" "$lib" "$refs" "$outer" "$old/genomes" "$fly" "$renew/excluded.fa"
bash "$s/ultra_live.sh" "$old/extra" "$lib" "$old/extended" "$old/mosaic/real" "$w/ultra"
bash "$s/copies_live.sh" "$v15" "$fly" "$refs" "$renew/excluded.fa" "$lib/library.fa" "$w/copies"
bash "$s/truncate.sh" "$w/trim" "$lib" "$renew" "$renew/excluded.fa" "$curated/transposon_sequence_set.gff"
python3 -B "$s/panel.py" "$v/base" "$w/splice" "$w/copies" "$w/protein" "$w/panel.tsv"
python3 -B scripts/tevox_origin.py --panel "$w/panel.tsv" --groups "$v/base/groups.tsv" \
  --ultrashort "$w/ultra/bundle/real" --output "$w/joint"
```

Use the [chromosome survey](../multihop/renew.md) for `$renew`
(full.fa, library.raw, fit/decisions.tsv and excluded.fa) and the
[FlyBase reference collection](https://github.com/bergmanlab/drosophila-transposons/tree/master/current)
used in alpha.15 for `$curated`. The [RefSeq assembly list](models.tsv)
determines all NCBI FTP paths. The scanner verifies [translation
checksums](models.sha256). Transcript validation additionally verifies
[GFF hashes](splice-models.md5). A release update may change a model
without a change of genome coordinates. Never override a hash mismatch.

## Model and sensitivity checks

The original eight intron leads had continuous coding sequence in dm6.
For each focal species use the first complete, unambiguous translated
window ordered by protein ID. Require a valid complete CDS, including
a terminal stop, with a uniquely placed matching intron. Search the two
40-residue windows without gaps against all proteins and isoforms. Every
32/40 match has at least two exact disjoint 4-residue seeds in the fixed
partition. Each side of the codon boundary must score at least 14/20.
Carry over the split codon phase, use transcription order on minus
strands and reject multiple genomic positions or a splice within 12 nt
of the predicted cut. In these data 107 intron positions and 22 continuous
positions passed, with no junction shifted by 1–12 nt in an accepted
window. The remainder stay unknown. The model searches share target
sequences and can share predictors. They are not biological replicates.

`history.py` gives the exact two illustrative backbones. The first
retains polytomies, the second introduces nested splits. Use Sankoff
costs with unknown tips unconstrained, optimize the root and require the
focal clade ancestor to have an intron. The two hypotheses differ only in
whether its immediate parent carried it. Compare conditional costs,
not probabilities. Each topology presupposes the focal clade. For the RNA
sensitivity analysis mask all positive tips lacking an RNA summary.
The alternative tree, omission panels and cost ratios do not change
family eligibility.

The post hoc recut arm takes the two annotated introns per site, plus a
second version of U000824 with six external species, pooling elegans and
rhopaloa. Omit the outer six bases at each end of each U000824 intron in
the internal homology check. Score global nucleotide similarity with
+2 matches, −1 mismatches and −2 per gap base. Compare each external
interior with all other unambiguous 55 bp GT–AG coding introns at least
50 kb from the focus in each carrier, then repeat with phase 0 only.
Use the larger of the two add-one empirical tail ranks and correct across
six test species. These ranks describe the observed background. They do
not establish that two entire introns are unrelated.

The exploratory truncation arm takes 80 non-vetoed paired REVIEW loci
from the earlier chromosome survey, ordered by the SHA-256 of the locus
ID. Both annotated spans must be at least 100 bp, differ by at most
10 bp and have complete flanks. Cycle through 20, 24, 30 and 40 bp
central windows, retaining the original external host flanks. Compare
first-choice IDs and explicit type/subtype labels, including the
curated GFF. For a longer match require each original species to have an
alignment to that reference spanning at least 80 bp, E ≤ 1e-10 and
covering at least 16 bp of the short window. These are selected,
correlated, naturally diverged sequences artificially shortened for
diagnosis. They are not a ground truth set of independent insertions.
