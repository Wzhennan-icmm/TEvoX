# Independent validation plan for the 49 retained TE loci

This check is frozen before outgroup fitting. Use all 49 alpha.10
dual/combined loci as given. No reference topology or focal species pair
enters discovery, and no anonymous indel can contribute to the TE table.

* From every occupied ingroup template, compare both the full body and the
  two joined 400 bp flanks against the seven complete outgroup assemblies.
  Align two independent 4.5 kb distal windows per template, 0.5 kb away
  from the projected edges. Skip unavailable windows. Use minimap2 2.30,
  asm20, k13 w7, EQX, retaining secondaries for competition checks.
* Require a high-quality primary crossing (MAPQ ≥ 30 and <255), both
  boundaries covered to 50 bp outside, ≥40 paired bases in the adjacent
  60 bp at ≥60% identity on each side, ≤12 gap columns within 24 bp
  of the edges, and no ambiguous projected edge >6 bp. For F require
  ≥80% body pairing, ≥70% identity on paired body bases, and the projected
  length within 25% of its template. Reject competing supported forms
  or near-equal placements. Reject ambiguous bases around the junction.
  Distal placement uses the existing TEvoX neighborhood rule on each side
  (≥200 aligned base pairs, MAPQ ≥20, orientation, order and ≤2 kb error).
* Call F or J only when ≥2 different occupied ingroup species support it,
  including at least one original annotated member. Require consistent
  supported form, contig, orientation of homologous flanks and both projected
  ends within 25 bp across species. Refuse discordant distal placements,
  conflicting source evidence and collisions with previous states.
  Reject J if overlapping existing droAna2 TE annotation, and F if it
  overlaps conflicting droAna2 TE annotation. The other assemblies lack
  the comparable BED track. Missing evidence remains unknown.
* Report new-only calls and a separate union with the unchanged, uncontradicted
  two historical droAna2 empty calls. Additional sensitivity subsets that
  require both sources annotated use the same mappings. An inferred F
  describes homologous body sequence, not a new annotation or TE family.

Details set before scoring. For minimap2 retain the same-form primary
with highest number of exact matches. A competing qualifying span (including
secondaries) within 10% in matched bases and a different placement vetoes
the call. A qualifying opposite form always vetoes. Exclude alignments
with an ambiguous base (nn > 0). Compare the relative direction of the
sources via both joined flanks. In target orientation the 400+400 bp
joined templates must have at least 5 percentage points lower global
edit distance than after reversing one of them.

Separate sensitivity run, not a rescue rule. Substitute the alpha.9
whole-genome BLASTn and its HSP scoring for the near minimap2 crossings,
using DUST, E ≤ 1e-8 and a competitor margin of 10 bits. Keep the same
distal and cross-source rules. Report disagreement rather than merging.
