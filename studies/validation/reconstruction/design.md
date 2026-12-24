# Pre-specified comparisons for alpha.15

Use alpha.14 commit f5b0241 as the fixed baseline. Keep the unmodified
assemblies, source panels and previously accepted and vetoed records.
Re-run the alternative D. elegans analysis with automatically detected
exact component aliases. Compare the actual calls to the earlier manual
64-component experiment. No sequence similarity cutoff can merge
near-identical copies. Do not promote this treatment by default.

Before seeing new target results, select a different elegans BioSample
(GCA_018152505.1), D. rhopaloa (GCA_018152115.1) and D. kikkawai
(GCA_047116395.1). Project the same 1,750 S/G and 270 U loci using the
same source coordinates and ancestral/observed thresholds. No baseline
or previous veto exists for an unseen assembly. Do not allow new
observations into the source panel. A second elegans assembly cannot
yield a second group. Require an independent projection to the same
state, contig and orientation with both boundaries within five bases
after bidirectional coordinate transfer of 2 kb each side. Reject
competing placements. Use independent 1 kb distal bands from both
sides with >=90% exact matches as local context checks. Report
unresolved and discordant cases separately. Preserve all denominators.
Test coordinate transfer with positives and rejection controls.

Run the original 519-site strict indel fit with unmodified calls,
automatic component treatment, then only cross-assembly supported
elegans calls, then also adding the two other species. Report the
subset with evidence in an original far genome separately. Treat
rhopaloa as one group with elegans as a conservative sensitivity
control, kikkawai as a separate group. Use 50 kb blocks, 2,000
bootstraps and seed 41. Report the status of all 17 original blocks.
A derived short state is not a TE insertion in yakuba and erecta.

For the 270 U candidates retain the old grouping. Count only directly
verified native joins from independent outgroup groups. Retained long
alleles oppose the ancestral-empty interpretation. Require at least
two groups and independent non-excluded repeat evidence at the same
position for a TE lead. Keep the additional flanking analysis separate.
Do not promote merely similar fragments or annotate missing calls
as absences. Report any exploratory follow-ups separately.

## Coordinate transfer controls

Before the combined test, simulate 48 redundant components and 24 cases
per negative class using seed 1528073. Each locus has one 12 kb component
in the first assembly and a second independently mutated version with
2.5% substitutions, half in either orientation. The 48 redundant
components are represented again in the unplaced sequences with the
same bases. Negative classes are a second true chromosome occurrence,
a secondary component differing by one base, a partial internal duplicate,
a 20 bp endpoint displacement, an orientation error, and the opposite
state label with corresponding changed boundary. Require both directions
of the cross-assembly check. Compare raw versus canonical assembly input.
The sample is designed to test ambiguity and consistency checks, not
to estimate genome-wide precision.

## Additional carrier validation

Separately run the original direct locator and independent flanking
returns on the 17 S and 270 U loci. Include two other assemblies per
target species, orena, santomea and teissieri. Use the same five
historical ingroup sources and the standard alpha.14 filtering rules.
Report short, retained, and missing or discordant calls per assembly.
These are controls for technical representation and allele distribution,
never votes for independent external groups. The two alternate assemblies
of the same species may share a strain.
