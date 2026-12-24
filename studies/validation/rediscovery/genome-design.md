# Genome discovery independent of annotations

Scan every FASTA record on the two 2025 GCA carrier assemblies against
dm6, droSim1 and droSec1. Do not select loci by repeat annotations, old
candidate lists, or the shared species tree. Index canonical 14-mers
unique in the complete carrier assembly. Locate jumps between paired,
collinear seeds in a control species. Fit one long interval between the
anchors with a banded nucleotide alignment from both ends. Preserve
tentative intervals, including those failing downstream checks.

Require two or more different short controls to support both carriers at
matching control coordinates. Use the separate carrier-to-carrier
whole-assembly EQX alignment to require consistent direction, crossing
both long alleles, matching inner and outer flanks and alignable bodies.
Stratify local alignments with relaxed boundary tolerance separately.
Mark missing sequence, competing intervals and overlapping nominations.
Do not interpret a failure to find a unique anchor as a biological state.
Family similarity, dual exclusions, replicate assemblies and independent
outgroups are required separately. The ascertainment design conditions on
the two named focal species and cannot validate the topology independently.

## Running the search

From the repository root, use `make discover-scan` to build the C++17
helper. `make install-discover PREFIX="$HOME/.local"` installs both
`tevox-discover` and `tevox-discover-scan`. The live scan uses about
1 GiB for the 14-mer table plus the indexed assembly and a query contig.
Each FASTA must be uncompressed, with fewer than 2 billion bases including
one separator per contig. Supply different species as controls. Names and
paths are checked but species identity must be established independently.

```sh
# Supply the precomputed whole-assembly PAF or create one with minimap2.
minimap2 -x asm20 -c --eqx second.fa first.fa | gzip > carriers.paf.gz
python3 scripts/tevox_discover.py --carrier A=first.fa --carrier B=second.fa \
  --control C=third.fa --control D=fourth.fa --paf carriers.paf.gz --output new-scan

# Original study layout, requiring the assemblies and earlier study tables.
bash studies/validation/rediscovery/genome_live.sh ../scratch new-study
# Independent decision replay from the sequence-free archive.
bash studies/validation/rediscovery/genome_replay.sh archive/genome new-replay
```

The study used minimap2 2.30, yakuba GCA_047112585.1 as query and erecta
GCA_047116545.1 as target in alpha.13's `renew/ye.paf.gz`. The replay
starts at paired features and follow-up alignment results. It compares
15 derived tables byte for byte. Regenerating the seeds or checking
sequence digests requires the assemblies. Coordinates are zero-based,
half-open on forward contigs. `alleles.tsv` has both bodies oriented
to the first carrier with 120 bp on each side. Digests cover the entire
oriented window. Row references start at one after the header.

## Selection and audit

The scanner examines successive locally collinear pairs of unique 14-mers.
It considers control gaps up to 460 bp and fitted carrier intervals of
28–12,000 bp. It cannot cover all repeat-rich loci. Of 160,992 raw jumps,
21,668 pairings met the same-control breakpoint and length prescreen.
A single primary EQX alignment at MAPQ 35–254 had to cross the first
carrier interval and both 500 bp flanks. The aligned body must match at
least half of the longer length. The feature table records minimum carrier
matches on either side in the nearest 100 bases and at 200–500 bases, plus
worst control edit distances in 120 and 300 bp windows. Sentinel values
999 and 999999 indicate unevaluated distances and endpoint errors.
All evidence is conditional on the primary alignment and anchor criteria.
Paralogous or missing assembly sequence can still affect assignments.

Overlapping proposals in either carrier form one group. Repeated votes
from one control and endpoint spreads over 25 bp are withheld. A strict
call requires two stringent control votes and spread at most 12 bp.
The main arm retained 504 STRICT and 1,297 RESCUE groups. It withheld
4,890 single-control groups, 434 conflicts and 33 competitions.

Two exploratory follow-ups remain separate.

* Among 589 single-control groups at least 100 bp in each carrier,
  578 yielded complete 900 bp flanks. Remapping native control,
  synthetically joined flanks and intact carrier windows retained four
  CONTROL_RESCUE groups with both full alignments in two controls.
  Six ARTIFICIAL_ONLY groups lacked that confirmation. The remaining
  402 conflicted and 177 had insufficient support.
* The W arm starts from jumps of at least 100 bp nominated in one
  carrier by multiple controls. It projects to the other carrier using
  the same EQX alignment, including inverse projection. The companion
  endpoints are inferred, so zero endpoint error is by construction.
  Of 342 passing feature groups, 148 overlapped earlier discoveries,
  71 were insufficient, 13 conflicted and 110 remained for review.

## Earlier intervals

The U comparison transferred 539 of 540 carrier coordinates from the
old 270 loci. U000516 had competing yakuba placements. The R comparison
uses all 1,837 older rows, including redundant nominations. Any shared
base on either carrier counts as overlap. Reciprocal overlap requires
at least half of both intervals on both carriers for the same prior ID.
50 kb distances use the nearest interval edges.

| Arm | Groups | U overlaps | R overlaps | No overlap | Beyond 50 kb |
|---|---:|---:|---:|---:|---:|
| Main | 1,801 | 169 | 7 | 1,625 | 570 |
| Supplement | 10 | 0 | 0 | 10 | 3 |
| W | 110 | 9 | 1 | 100 | 45 |

The separate MARINA reference was missed by all three arms. Only erecta
showed the raw jump, and the supplied carrier alignment lacked coverage
there. Absence of panel overlap does not establish event independence,
TE origin, insertion polarity or species-tree support.
