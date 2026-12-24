# TEvoX alpha.17 · Reference families and genome-wide rediscovery

[Results in Chinese](../../../docs/REDISCOVERY.zh-CN.md) · [Pre-analysis rules](design.md) · [Reference matching](family.md) · [Genome search](genome-design.md) · [Annotation search](split-results.md) · [RefSeq](refseq.md) · [Profile comparison](profile.md)

## Replay

Use the matching source or Linux archive. From its root, use Python 3.8+, Bash, gzip, diff and cmp. No network, FASTA, compiled scanner, BLAST or minimap2 is required for this step.

```bash
v=../TEvoX-validation
(cd "$v" && sha256sum -c SHA256SUMS)
bash studies/validation/rediscovery/replay.sh "$v" recheck17
```

Use a fresh output directory. This replays decisions from archived features, including precedence of vetoes, duplicate-reference competition, physical overlap, assembly transfer, signed consensus matches, per-species allele states and review flags. Replaying a decision does not repeat the search, generate a new null distribution, or confirm annotation quality. Read `ledger.tsv` for one line per genomic nomination. `split_result/decision.tsv` and `focus/` describe the separate annotation search. The two MARINA nominations and the diagnostic recut refer to one locus.

## Use on another data set

Build with a C11 compiler, C++17 compiler and Python. Put BLAST+ and minimap2 on PATH. Use FASTA identifiers unique within each file, spelled exactly as in PAF and exclusion tables.

```bash
make install-discover install-ultrashort PREFIX="$HOME/.local"
export PATH="$HOME/.local/bin:$PATH"
tevox-families --library all.fa --exclude-refs exclude.txt --output families
minimap2 -x asm20 -c --eqx second.fa first.fa | gzip > carriers.paf.gz
tevox-discover --carrier A=first.fa --carrier B=second.fa \
    --control C=third.fa --control D=fourth.fa --paf carriers.paf.gz --output genome
tevox-ultrashort --families families/members.tsv --alleles genome/alleles.tsv \
    --library all.fa --exclude-refs exclude.txt --deep --output profiles
```

Supply every FASTA record, including unplaced sequences and the excluded references. An optional curated GFF can add names for FlyBase records. Carrier and comparator FASTAs must be uncompressed and each shorter than the scanner's two-billion-position limit. A supplied PAF must represent the first carrier as query. See [genome-design.md](genome-design.md) for memory needs, coordinate conventions and grouping. Only use distinct species as comparators. Distinct file paths do not demonstrate biological independence. Check body length before using the short-profile workflow (1–2,048 bp with 120-bp flanks). With no candidates there is no downstream test to run.

The final command performs triage. Without a matching `--audit` from `tevox-mosaic`, positive short matches stop at UNAUDITED or earlier. Build a fresh historical and host-context audit on the same allele table before treating any lead as credible. Do not infer absence from failed mapping, and do not import review results into a tree. Use the legacy mode by omitting `--families` and `--deep`. See [the earlier guide](../origin/README.md) for the established audit and old replay format.

The deep option raises the fixed maximum from 8,191 to 65,535 randomizations per profile. Both modes stop after eight exceedances, including ties. Bonferroni correction covers the entire input, even when ambiguous or ineligible cases are retained. At the deep limit a panel larger than 3,276 cannot attain a corrected P of 0.05. Do not rescue a failed result by splitting the denominator. Cluster membership is bound to SHA256 digests of all normalized input sequences. Only a different record of the same cluster with matching relative direction and ≥80% reciprocal query overlap can be ignored as a runner-up. Ties on one record, different signed clusters and excluded competitors still count. Retain both raw and adjusted competitors. This ignores some redundant models without adding scores or inventing a coordinate map across members.

## Live fly study

The following is the study layout, using the previously acquired inputs in `../scratch`. The sequence-free validation archive alone cannot execute these commands. See the linked protocol files and earlier studies for input provenance. Tools used were minimap2 2.30 and NCBI BLAST+ 2.16.0. The C++17 helpers require a local compiler.

```bash
s=studies/validation/rediscovery
b=../scratch
g="$b/a9/genomes"
lib="$b/a15/mosaic/raw3"
h="$b/a13/renew/excluded.fa"
d=study17
mkdir "$d"
make discover-scan ultrashort-scan
bash "$s/family_live.sh" "$lib/library.fa" "$lib/exclude.txt" "$gff" "$d/family"
bash "$s/profile_live.sh" "$b/a16" "$lib" "$d/family/real" "$d/profile"
bash "$s/genome_live.sh" "$b" "$d/genome"
bash "$s/split_live.sh" "$b" "$d/split" "$d/family/real/members.tsv"
python3 -B "$s/focus.py" forward "$b/fly" "$g" "$d/focus"
python3 -B "$s/focus.py" back "$b/fly" "$g" "$d/focus"
python3 -B "$s/focus.py" score "$d/focus" "$d/focus"
python3 -B "$s/focus_relatives.py" align "$b/a9/polarity" "$d/focus"
python3 -B "$s/focus_relatives.py" score "$d/focus" "$d/focus"
bash "$s/refseq_live.sh" "$d/genome" "$d/focus" "$g" "$d/refseq"
for arm in candidate unilateral; do
    x="$d/genome"
    if [ "$arm" = unilateral ]; then x="$x/one"; fi
    python3 -B "$s/candidate_live.py" "$x" "$lib/library.fa" "$h" "$d/$arm"
    python3 -B "$s/copy_live.py" "$b/fly" "$x" "$d/$arm"
done
bash "$s/deep_live.sh" "$d/genome" "$lib" "$d/family/real" "$d/deep"
python3 -B "$s/deep_expand.py" "$d/genome" "$lib" "$d/family/real" "$d/deep" "$d/deep_all"
python3 -B "$s/period.py" "$d/genome" "$lib/library.fa" "$d/deep_all/summary.tsv" "$d/period.tsv"
c++ -O3 -std=c++17 "$s/cycle.cpp" -o "$d/cycle"
python3 -B "$s/cycle.py" live "$d/cycle" "$d/genome" "$lib" "$d/family/real" "$d"
python3 -B "$s/cycle.py" score "$d" "$d"
cp "$b/a16/TEvoX-validation/base/groups.tsv" "$d/groups.tsv"
python3 -B "$s/polarity_live.py" "$b" "$d/genome" "$d/polarity"
python3 -B "$s/polarity.py" "$d" "$d/joins"
python3 -B "$s/candidate.py" "$d" "$d/search"
python3 -B "$s/ledger.py" "$d" "$d"
```

Set `gff` to the FlyBase reference GFF whose digest is listed in [family.md](family.md). The three short comparators in discovery and the twelve downstream genomes serve different roles. The latter repeat the same three near controls and add nine external species. A, G, W, R and U are local identifiers, not independent observations. All genomic intervals use zero-based half-open coordinates. The historical consensus coordinates in `split/consensus.tsv` are one-based and inclusive.

## Evidence fields

- `search/evidence.tsv` lists the reference, signed family, unmasked sensitivity and historical copy pairs. The final sign is the alignment orientation relative to the representative. Masked BLASTN hits use E ≤ 10⁻⁵. Strong hits require E ≤ 10⁻⁷, ≥70% identity, ≥32 bp, ≥40% of the body and trinucleotide entropy ≥3.7. Registration requires ≥70% reciprocal overlap on a shared member and strand. The weaker of two bit scores ranks each registered match. Review requires a lead of more than 8 bits over another registered group, and a classified model. Unmasked hits are exploratory.
- Sequence vetoes use ≥24 bp of the allele on a quarantined reference, historical exclusion record or named excluded annotation. Historical copies use a separate six-assembly search with an 11-mer, DUST, E ≤ 10⁻⁶ and at most 100 targets per assembly. Self matches can occur. A copy name alone never qualifies. A host warning uses the alpha.15 crossing test. Neither these searches nor the family labels rule out all related elements.
- `deep/` is the 504 strict screen. `deep_all/` reuses those profiles and recomputes correction over 1,811 G calls, including ten exploratory controls. W endpoints were imputed in one carrier and were excluded from permutation discovery. These nested screens are sensitivity checks. They are not independent confirmations. A six-column block permutation diagnostic was added after noticing short repeats. It enumerates all permutations of complete units, leaving any trailing columns fixed. The fractions are descriptive. A matching period of 1–12 with at least three repeats and ≥65% shifted identity in both carriers is flagged without changing primary calls.
- `joins/geometry.tsv` requires all four queries (two native and two cut, ±1,200 bp) to agree at a single location in a comparator with 40 ≤ MAPQ < 255. Any missing, masked, displaced, ambiguous or conflicting span prevents a call. The two near joins and two external groups screen uses the conservative pooling of suzukii with biarmipes and elegans with rhopaloa. Geometry is a screen only. It does not replace the earlier independent arm and return checks. A F call describes length and paired homology, not a certified ancestral TE.
- `ledger.tsv` joins the screens by locus ID. Flag order is exclusion, incomplete assembly transfer, splice risk, host overlap, unproven family and finally outgroup checks. Inspect all columns for simultaneous failure modes. No automatic phylogenetic state or bootstrap is produced.

## Seedless follow-up of the five loci with external joins

The 345/440 bp locus is excluded by its DNAREP1_DM match. For each of the remaining short pairs scan the full library on both strands with the Myers recurrence. Minimize the larger edit distance of the two complete queries at a common reference endpoint. This allows unequal lengths. The two alignments can start at different positions. Report the next cluster, the best quarantined reference and 19 matched controls obtained by permuting three-column blocks of the aligned pair. A short local match is not a family assignment.

For G003120, the best apparent hit overlaps the tandem tract also hit by G003165. Repeat the comparison on the entire nonquarantined set for all 720 possible orders of the six complete six-column units and keep the last column fixed. This additional comparison is exploratory. Neither its selection nor its unit size was specified in advance.

```bash
c++ -O3 -std=c++17 "$s/short_edit.cpp" -o "$d/edit"
python3 -B "$s/short_edit.py" live "$d/edit" "$d/genome" "$d/joins/geometry.tsv" \
    "$lib/library.fa" "$d/family/real/members.tsv" "$d"
python3 -B "$s/short_edit.py" score "$d" "$d"
python3 -B "$s/hexamer.py" live "$d/edit" "$d/genome" \
    "$lib/library.fa" "$d/family/real/members.tsv" "$d"
python3 -B "$s/hexamer.py" score "$d" "$d"
```

## Additional unmasked audit

After writing the ledger, run the following from the same shell to check the three profile leads, four short loci with joined geometry and three periodic sensitivity examples. G005035 is already vetoed by a 274 bp exact historical match and is omitted here. These ten rows are a targeted follow-up, not a replacement for the full permutation denominator. The archive retains the four TSVs and omits the FASTA.

```bash
bash "$s/followup.sh" "$d" "$d/genome" "$lib/library.fa" "$h" "$d/followup"
```
