# TE bridge assay · frozen search rules

The alpha.11 panel of 49 double-excluded loci has already been scored.
Inspection before this assay shows that **none** has two occupied
yakuba and erecta positions without a third observed carrier. Recovering
more outgroup junctions alone cannot make those 49 loci directly
support that pair. Keep all 49 for an ancestral-state sensitivity assay,
and separately open the original alpha.8 search panel (597 loci whose
only two occupied genomes are yakuba and erecta). Those 597 were chosen
using the species pair of interest and are discovery targets only.
Previously untyped indels are in neither set.

* For the 597 remove TART-related and DNAREP1/DINE-1 names. Require both
  source bodies of at least 60 bp to pass the historical complexity filter,
  and the same unflagged reference in the historical nine-library panel
  under DUST-on BLASTN (word size 7, E ≤ 1e-8, identity ≥70%, alignment
  covering ≥60% of each query). Veto references that also passed for
  previous excluded controls. Veto whole loci matching an excluded
  genomic fragment at ≥85% identity and ≥70% query coverage with E ≤ 1e-8
  under either DUST setting as in alpha.9. Report each gate. Retain only
  loci with two original annotations as possible independent positive
  evidence. Record single-annotation leads separately. A sequence-library
  match can be circular and does not establish a gain.
* For surviving discovery loci require two-carrier support with the
  exact alpha.11 full-body vs joined near alignment, four distant
  anchors, and target BED checks. Test the three relatives (orena,
  santomea, teissieri) as independent **intermediate references**.
  Accept only full, unambiguous configurations in these relatives as
  intermediate templates. Project all direct carriers and intermediates
  to the three other ingroup and seven outgroup assemblies. A credible
  empty is supported by the original pair and by at least one intermediate
  with two distal anchors, same orientation and both boundaries within
  25 bp. Competing configurations or distal conflicts veto it. Require
  ≥1 other ingroup empty, two uncontradicted external groups (suzukii
  and biarmipes are one group), and both relative lineages (orena,
  and either santomea or teissieri) represented. Absent calls stay
  unknown. Inspect passing candidates for other copies, terminal
  truncation and host flanks before any interpretation. Do not add
  preselected candidates to a tree.
* For the existing 49, use **observed ingroup empty sites** as intermediate
  references. For each extract a continuous 800 bp query around the
  old midpoint and the two separate 4.5 kb distal anchors. Align to
  all seven outgroups using the alpha.11 parameters and competition,
  quality, and orientation tests. A new junction needs a validated
  alpha.11 original occupied-template join, plus one agreeing real
  empty-template join, and no credible contradictory near or distal
  evidence. Read original carrier evidence before accepting the cut.
  Existing historical states and annotations can veto inconsistencies.
  Empty-template matches alone are not empty sites. Count only independent
  external groups, never intermediate templates. Keep results separate
  from the historical two-carrier rule. No new family can be identified
  by this sensitivity arm.

No threshold will be adjusted to recover any particular clade. Report
all candidates and failures, including the case with no survivors.
