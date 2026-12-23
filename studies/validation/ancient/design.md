# Untyped indels as a separate control, alpha.10

Freeze before tree scoring. These loci and priorities have been explored previously.
This is a sensitivity experiment on the same genomes, not an independent cohort.

* Use all 15 unordered comparisons, both directions of the gap, no species topology or priority list in discovery. Reuse the alpha.8 ≥80 bp indel and flank filters. For an informative event require ≥2 long alleles and ≥2 joined junctions, all cross-state projections, strand consistency, only one placement per genome, and independent within-state colocation in primary alignments. Demand ≥75% global identity for every long pair. No filling in missing calls. Mask the entire locus on any overlapping merged TE annotation at the gap or junction or significant BLASTn match to the six-genome TE bodies or the alpha.9 library (E ≤ 1e-8). Both excluded families are included in these masks. No claim that retained sequence has non-TE origin.
* Infer unrooted maximum compatibility across **six** genomes, without prescribing the ancestral allele. Evaluate every split with the same rule. Require ≥3 uniquely supporting loci in ≥3 distinct 50 kb linkage components on the consensus across optima, ≥70% bootstrap at both locus and 50 kb component level (2,000 draws each, seed 41), persistence after dropping each mapped D. melanogaster arm and after dropping all loci within 50 kb of the 14 priorities. Form components by transitive proximity in any observed species, including joined alleles. Do not assign artificial family IDs.
* Report sensitivity to linkage distance, to all 134 previous intervals, to five-taxon projection and to requiring outgroup observations. Where outgroup data are absent, explicitly distinguish an ingroup bipartition from placement of the outgroup. Further alignment panels or relaxed gap thresholds are exploratory. Never pool these characters with TE insertions. Keep the existing TE-only family tests and exclusion rules intact.

### Exploratory short variants, added after inspecting the large-gap calls

All 17 retained ≥80 bp events lack droAna2 observations. Test a disjoint
10–79 bp panel with the same mapping and fit criteria, but ≤3 bp spread at
each breakpoint, a 20 bp annotation guard on either side, normalized
short-sequence complexity, and rejection of tandem copies matching an
adjacent tract at ≥80% identity. Test independent outgroups by projecting
short alleles and examining both flanks. Report each panel separately.
