# TEvoX alpha.18 · Shared breakpoints and short repeats

[Main results](../../../docs/BREAKPOINT.zh-CN.md) · [Design](design.md) · [Junction](junction.md) · [Adjacent TA](adjacent.md) · [Relatives](relative.md) · [Period design](period-design.md) · [Phase audit](period.md) · [Matched interruptions](interruptions-design.md)

## Reproduce the archived decisions

From the source or Linux archive root, use Python 3.8+, Bash, cmp and diff. Extract the matching validation archive alongside the source. Choose a fresh destination.

```bash
v=../TEvoX-validation
(cd "$v" && sha256sum -c SHA256SUMS)
bash studies/validation/breakpoint/replay.sh "$v" check18
```

This verifies seven sections. The archive retains measurements, alignment summaries, Monte Carlo ranks or counts, and anonymous class counts. The replay recomputes decisions and derived tables. It does not regenerate underlying alignments, sequence searches, permutations or assemblies. Figures are descriptive for these panels. The focal locus and diagnostic subsets were previously selected. None of the outputs constitutes a new tree character.

## Apply to new data

```bash
make install-host install-ultrashort install-period PREFIX="$HOME/.local"
export PATH="$HOME/.local/bin:$PATH"
tevox-breakpoint --windows site.tsv --output joint
tevox-host --donors donor.tsv --windows distal.tsv --draws 999 --output host
tevox-ultrashort --alleles alleles.tsv --library te.fa --exclude-refs exclude.txt \
    --families members.tsv --deep --output profiles
tevox-period --alleles alleles.tsv --library te.fa --exclude-refs exclude.txt \
    --families members.tsv --ultrashort profiles --output conditional
python3 -B studies/validation/breakpoint/short_review.py --alleles alleles.tsv \
    --library te.fa --period conditional --output follow-up
```

All input tables have tab-separated headers. Use unambiguous DNA in the supplied orientation and zero-based half-open assembly coordinates. See the [preceding workflow](../rediscovery/README.md) for the signed library, checks on host context and allele files. Never split a panel into smaller batches to meet a significance threshold. In particular, do not use a candidate-only subset as the original panel.

* `site.tsv` has columns `sample role group contig origin strand start end sequence`. Supply one locus with 2–8 long and 2–8 short windows. Start and end are absolute coordinates of the proposed long interval or the same provisional cut for a short allele. Origin is the leftmost genomic position of the window on either strand. See [junction.md](junction.md) for filtering, score models and output fields. T and A annotations address the MARINA hypothesis specifically.
* `donor.tsv` has columns `locus_id species left right`. Provide 2–32 donor species per locus, at least 48 called bases per arm with the cut between them. `distal.tsv` has columns `locus_id target contig start strand sequence`. Use one 100–20,000 bp pre-oriented window per locus and target, independently located by outer anchors. Start is the lower genomic coordinate. Negative-strand sequences must already be reverse-complemented. A target cannot donate to the same locus. Related donors can still be correlated.
* `tevox-host` compares 36 bases per arm using free target prefixes and paired terminal columns. A match scores +2, mismatch −2 and a gap of n bases costs 5+n. At each cut take the second-largest donor statistic L+R+2 min(L,R). Compare the window maximum with maxima from shuffled six-base blocks (any tail remains in place). Use (1+exceedances)/(1+draws), multiply by the number of supplied targets across loci, and require ≤0.05. The default 499 draws support up to 25 windows at this resolution. Larger panels need ≥20N−1 draws, up to 9,999. Each of two donors needs ≥18 on both arms. A peak outside ±6 must be at least 8 points worse, and all cuts within 4 points of the maximum must span ≤6 bases. Independent arm peaks must be within 6 of the joint peak. Moving the donor cut by ±12 must shift the target peak accordingly within 4 bases. Candidate and near-peak bounds are cut coordinates, including both limits. A weak arm takes precedence. LOCAL_REVIEW addresses continuity in this window only. Require independent validation of orthology, orientation and polarity.
* `tevox-period` consumes a complete joint scan, checks the winner and competitors, and applies the conditional tests in [period.md](period.md). Repeated `--inspect ID` also measures failed upstream calls without promoting them. The exploratory `short_review.py` analyzes nominated or inspected short hits up to 63 aligned bases and verifies allele and reference observations. Use it on unmodified period results. No period or unsupported phase is missing evidence. No change is made to the original decision.

## Repeat the measurements

The study uses the curated fly data from [alpha.17](../rediscovery/README.md) and earlier rounds. Retain the original scratch layout, including the six UCSC assemblies and TE BEDs in fly, a9/polarity, a13/renew, a15/mosaic/raw3, a16, and a17/{TEvoX-validation,genome,focus,split}. See the individual sections for source requirements. The archive alone has no genome sequences. Use C++17, minimap2 2.30 and BLAST+ 2.16 on PATH. The 6 kb windows must be the same length and orientation as in the previous study. Rebuilding the six-genome search is CPU intensive.

```bash
s=studies/validation/breakpoint
b=../scratch
d=fresh18
mkdir "$d"
make host-scan ultrashort-scan period-scan
bash "$s/junction_live.sh" "$b/a17/split" "$d/junction"
python3 -B "$s/adjacent.py" --junction "$d/junction/bundle/marina" \
    --windows "$d/junction/input.tsv" --output "$d/adjacent"
bash "$s/relative_live.sh" "$b" "$d/relative"
python3 -B "$s/distal_live.py" "$b/a17/split" "$d/host"
python3 -B "$s/distal_landmarks.py" "$b/a17/split" "$d/host"
python3 -B "$s/distal_score.py" "$d/host" "$d/host"
bash "$s/dispersal_live.sh" "$b" "$d/dispersal"
bash "$s/period_live.sh" "$b" "$d/period"
bash "$s/period_challenge.sh" "$d/bench" "$d/period"
python3 -B "$s/period_score.py" "$d/period" "$d/period"
python3 -B "$s/interruptions.py" live "$b" "$d/period" "$d/bench/holdout" "$d/interruptions"
c++ -O3 -std=c++17 "$s/winner.cpp" -o "$d/winner"
python3 -B "$s/winner.py" live "$b" "$d/period" "$d/winner" "$d/interruptions"
```

## Interpretation of secondary checks

**Distal.** Use three near cuts estimated in the shared-cut fit. The near back-check is correlated with the fit. At three other dm6 positions, identify conserved markers by reciprocal long local alignments (≥400 columns and gapless across the nearby eight bases). Twenty-one mappings pass. Test each in an 840 bp crop, then interrupt it with a 96 bp segment. Cross-outgroup consistency in mapped.tsv refers to the proposed maxima even when the arms fail. A reciprocal projection of two weak sites cannot validate either. Reported simulation controls use 3 donors, 4% donor divergence and 10%, 20% or 30% target divergence. Panels are calibrated separately.

**Dispersal.** For 15 fixed query pairs, scan both strands with Myers edit distance, resetting at ambiguous bases. Retain one common-end hit per nonoverlapping 50 kb endpoint bin, minimizing the worse relative distance then total edits. Results at ≤1/3 and ≤1/4 use this ranking. Label the union of longest optimal suffixes. A veto overlap wins, otherwise a single TE family and relative orientation must cover ≥90%. Only strict hits ≥25 kb from contig ends in dm6, droSim1, droSec1 and droAna2 contribute to enrichment. Compare the maximum signed-label count with 499 random shifts of 1–25 kb, shared within each contig per draw, then multiply by 15. Require at least three bins and two assemblies. Background shifts may include gaps. Orthologous bins and homologous assemblies can recur, and annotations can be incomplete. Counts are diagnostics. The two original carrier assemblies stay separate.

**Interruptions.** At each reference phase with a strict majority, tally mutually matching minority labels in reference and unanimous columns of at least two called carrier groups. Given the counts a and b of one label, selecting j matched columns has weight C(a,j)C(b,j)j!. Multiply these polynomials over minority labels, then multiply coefficient j by (n−j)! for the other positions in the phase. Binomial inversion recovers counts of permutations with exactly j matches. Convolve over phases for the right tail. The unit test checks against exhaustive enumeration. The matched challenge uses a fixed aligned reference. The secondary winner check instead shuffles the entire joint query within its observed phases and reruns best-hit selection 9,999 times on the original non-excluded library using the same seeded scoring engine. Count priority hits whose reported local tail is no larger than observed. Scale by the original panel size. This post-hoc check addresses reference selection only conditionally on the chosen period. It cannot rescue an upstream failure.
