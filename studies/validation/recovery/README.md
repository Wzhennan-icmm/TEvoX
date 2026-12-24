# TEvoX alpha.19 · Recovering host junctions and replicated interruptions

[Results](../../../docs/RECOVERY.zh-CN.md) · [Host test](continuity.md) · [Cross-species brackets](bridge.md) · [Copy recruitment and coding checks](copies.md) · [Statistical design](replicate-design.md) · [Natural control design](natural-design.md)

## Verify the archive

Run from the matching source or Linux bundle root. Extract the validation ZIP alongside the code. Use Python 3.8+, Bash, gzip, diff and cmp. A fresh output directory is required.

```bash
v=../TEvoX-validation
(cd "$v" && sha256sum -c SHA256SUMS)
bash studies/validation/recovery/replay.sh "$v" check19
```

Replay re-evaluates local host transfers, bridge brackets, copy blocks, coding overlaps, conditional permutation tails and review decisions, and compares all derived summaries. It uses archived observations including previous calls, measured alignments, per-phase counts, simulation labels and comparator flags. It does not redo whole-genome alignments, extract new copies, infer periods from sequence, resample or independently verify the annotations. There are no raw genomes in the archive.

* `host.tsv` joins the focal projections and bracket checks. Read the decision and uncertainty before using a coordinate. A candidate outside the bracket is an inconsistent localization.
* `loci.tsv` covers ten short G candidates and 80 historical R truncation controls. A dot denotes missing evidence or the anonymous label. The short, directly selected panel covers 15 of the 90. Eligibility from one locus is never applied to another.
* `continuity/performance.tsv` compares the two localization commands, `replicate/performance.tsv` and `changes.tsv` compare matched simulations, `replicate/legacy_counts.tsv` covers the old simulation, and `natural/performance.tsv` covers annotated repetitive fragments.
* `copies/coding/` includes the RefSeq mapping and host transcript conflict for R001713. Missing gene annotation alone never validates a TE.

## Apply to new data

```bash
make install-continuity PREFIX="$HOME/.local"
export PATH="$HOME/.local/bin:$PATH"
tevox-continuity --donors donors.tsv --windows windows.tsv --draws 999 --output transfer
tevox-replicate --panel aligned.tsv.gz --panel-size 1000 --output repeat-check
```

The install target includes both Python commands and the C++17 continuity scanner. See [host formats](continuity.md). Require previous independent evidence of orthology and verify both arms against the complete assembly. No command in this release adds a character to a tree.

The repeat input is a TSV, optionally gzip-compressed, with header `locus_id sample block family role aligned`. Keep identical column coordinates and orientation within each locus. Sequence widths supported here are 12–96 with ACGT, N or gaps. Require two or more distinct query blocks with family `.` and role `query`. Supply non-focal copies with role `copy` and previously harmonized family labels. Use `.` for unlabelled and `VETO` for any quarantined record, including the alias-expanded exclusions from earlier studies. In addition the inherited DINE-1, DNAREP1 and TART pattern is always checked. Assign one block ID to all alternative assemblies, nearby or orthologous projections of the same insertion. Block IDs are local to the locus. Sample IDs must be unique within locus. The caller is responsible for identifying biologically independent blocks. A repeated sample with a new block ID could create false replication.

Use the original number of loci as `--panel-size`, at least the number in the file. The default counts all input loci. Only pass `--independent` when the recruitment and column alignment of each copy were fixed independently of the short query signal. Short-query-driven ranking defaults to diagnostic evidence. Preserve prior exclusions, conflicting annotations, boundary screens and locus-specific outgroup requirements regardless of an encouraging tail. The CLI does not know about upstream project annotations that were not supplied. Replay with `tevox-replicate --replay repeat-check --output again`.

### Calculation

1. Collapse each block to unanimous called bases, masking conflicts. Mixed family blocks lose their labels and any veto takes precedence. Form the query consensus from unanimous bases in at least two carrier blocks. A family base requires at least three agreeing blocks and two-thirds of called blocks. The query never votes in its own donor profile.
2. For each lag k from 1 to min(12, floor(width/2)), average the likelihood of the donor profile over four equiprobable template bases per phase. Use a 0.88 match probability and 0.04 per alternative, ignoring missing calls. Compare to independent uniform bases. A positive log likelihood ratio is required. Keep all lags within two natural log units of the best. This is a working model for short periodic tracts.
3. Use only positions called in both profiles. A deviation must agree in both and differ from a strict donor-phase majority. For every retained lag require at least two such positions and at least three blocks that each match at least two of them. The contributing positions may differ by block. Require ≥75% overlap across all columns and ≥80% agreement within overlap.
4. For each lag, permute the carrier columns within phase, conditional on the two fixed called masks. Count exact matches to the donor consensus at all comparable positions. The test statistic includes modal positions as well as deviations. For a base with donor and query counts a and b, the coefficient of degree j is C(a,j)C(b,j)j!. Multiply polynomials over bases. Multiply coefficient j by (phase size minus j)! and apply binomial inversion to count permutations with exactly j matches. Convolve across phases and take the inclusive right tail. Use the largest tail over the retained lags. This conditional null depends on exchangeability within the true phase. The estimated lag can be wrong.
5. A local tail ≤0.01 and all support checks give a priority flag. Unlabelled or excluded profiles cannot establish a family. A competing priority blocks unambiguous review. Only a unique named signal, external ascertainment, and a tail multiplied by the number of tested groups at that locus and the original locus count ≤0.05 yield COPY_REVIEW. The latter controls multiplicity under valid conditional nulls and fixed ascertainment. It cannot compensate for selecting copies or alignments with the tested short sequence. Features include an input digest, counts and support statistics, without the bases.

### Benchmark scope

`single18` uses the alpha.18 fixed-reference interruption test with its original 0.05 cutoff. For stress references carrying gaps, this older test works on the gap-free projection, which can shift phases. `one19` is a controlled ablation on the same alignment grid as the new test using the first copy with only the minimum block count reduced to one. An initial implementation compacted missing columns in this ablation as well. It was corrected to preserve alignment coordinates, and the blinded multi-copy outputs and complete-reference results were verified unchanged. `multi19` requires a unique priority and `panel19` requires COPY_REVIEW. The single-copy simulations use the first target family. Both families compete in the stress test for multi-copy review. Counts of correct positive calls and of false negative-control nominations are separate from wrong-family counts. Tests do not re-estimate historical family labels.

For the previous holdout, the oracle uses the intended full reference tract. The winner analysis uses the local top hit of the alpha.18 search. Seven copies with 12% substitutions are simulated from that model, so these are post-selection diagnostics. Only the two hard negative strata and TE_UNIT are revisited. A missing hit or span below 12 stays in the denominator. No earlier call is upgraded.

## Regenerate measurements

For a complete rerun use the prior scratch layout documented in [alpha.18](../breakpoint/README.md). The external transfer and bridge require their original 6 kb windows, the fly UCSC assemblies and full PAFs, expanded outgroups, BLAST+ 2.16 and minimap2 2.30. The masked-copy and coding checks use earlier alleles, assemblies, annotations and references. Follow [continuity](continuity.md), [bridge](bridge.md) and [copies](copies.md) for live commands. Set the corresponding feature directories in the new validation root to `continuity`, `bridge` and `copies`. Run the following from the source root, with a fresh directory for the replicate experiment.

```bash
s=studies/validation/recovery
d=fresh19
b=../scratch
mkdir -p "$d/replicate"
# The two matched challenges require only Python and the source.
python3 -B "$s/replicate_study.py" live "$d/replicate"
# copies-new contains the two measured alignments and its bundle.
python3 -B "$s/replicate_live.py" empirical copies-new "$d/replicate"
python3 -B "$s/replicate_live.py" historical "$b/a18/period/bench/holdout" "$d/replicate"
python3 -B "$s/natural.py" live "$b/fly" "$d/natural"
python3 -B "$s/ledger.py" reference "$b" "$d"
python3 -B "$s/ledger.py" score "$d" "$d"
```

The natural pilot scans 48-base windows at a stride of six. Each 60-base arm needs a shared exact 10-mer in one of six tiled positions, ≥45 matching bases and a unique joint best placement, with no indels in the projected span. All donors and carriers exclude the pilot. Two carriers and at least three other physically separated copies are required. The annotation label and long flanks are proxies for family origin. Eight negatives per retained tract share the same background and are correlated.
