# Testing independent TE evidence on previously selected intervals

Starting point f572971. Use all 14 priority intervals and keep the 120
remaining alpha.8 candidates as a separate screen for missed families.
Preserve input ordering, coordinates and segment membership. Selection
favored one species pair, so these are follow-up tests of known hypotheses.
Never infer absence from a failed alignment or lack of annotation. Keep
the six original taxa in the tree. Additional assemblies per species,
near relatives and outgroups are validation only.

1. Remap both boundaries from each carrier to two more assemblies of that
   species, independently of the candidate body. For each side use a
   1,200-base anchor. Require primary MAPQ 30–254, query coverage ≥80%,
   identity ≥90%, terminal clipping ≤8 bp, and no competing near-equal
   placement. Require matched contig, orientation, order, no assembly
   gap, length within 20% of the original and end-to-end identity ≥80%.
   Map the accepted pair back to the original assembly with both boundary
   errors ≤10 bp. An unresolved projection is never an empty site.
2. Screen the original and replicated segments against species-specific
   TE references. A library label alone cannot distinguish a TE from a
   duplicated host sequence. Require compatible TE family and consensus
   segment in both carriers, replicated in newer assemblies, independent
   copies outside the orthologous locus or other independent TE annotation,
   and no near-tied incompatible family. Repeated segment matches extending
   into shared flanks require additional review. Never count multiple local
   alignments, assembly versions or reference aliases as independent events.
3. Require at least two confirmed noncarrier positions with intact joined
   flanks, and check the ancestral state in external species. Conflicting
   or unpolarized changes remain exploratory. Do not use the known
   topology to fill missing states. Retain the unaugmented inference for
   comparison. Any site found only through focal discovery must be
   distinguished from independent genome-wide support.
4. Exclude both DNAREP1_DM and TART_DV from all study trees. Use alpha.8
   stability criteria with 2,000 bootstrap refits per sampling scheme,
   seed 41, all optimal trees, three shared unique IDs across at least
   three families, ≥70% by locus, 50 kb block and family, and persistence
   after removing each additional family. Inference does not read a reference
   tree. The reused panel is exploratory.
