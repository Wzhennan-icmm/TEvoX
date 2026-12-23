# Joint outgroup study, alpha.11

Plan recorded before scoring the new real-data matrices. The six-assembly
panel and alternative outgroups have already been explored. No claim of
a blind species-tree benchmark is made. New localization challenges have
their own separate controls.

* Reuse the alpha.10 calls for the 1,733 short indels, 17 long indels and
  49 double-excluded TE loci. Do not mix TE and untyped indel evidence.
  Freeze ingroup membership, not ingroup relationships. A reference tree
  may be used only to assess output. Preserve the old programs and defaults.
* Use seven physical outgroups. Collapse suzukii and biarmipes into one
  sampling group for a redundancy check. Treat the other five separately.
  In the primary joint fit require at least two observed groups and **no**
  conflicting outer observations. No vote for a majority, no absent call
  inferred from failed mapping, and no extra copies of a locus for additional
  species. Use only derived ingroup states with at least two observed
  carriers and one observed noncarrier. For TE gains require an observed
  empty outer configuration. Optimize the single-change compatibility
  criterion over all 105 rooted binary resolutions of five ingroup species.
* A retained clade needs at least three identical uniquely placed locus IDs
  across all optimal trees, spanning three distinct transitive 50 kb blocks.
  Require ≥70% locus and linkage-block bootstrap, 2,000 draws with seed 41.
  Require at least three unique placements after dropping each outgroup
  sampling group, each observed dm6 arm and the old 14 neighborhoods (±50 kb).
  Recompute outer agreement after deletion, including previously conflicting
  loci. TE also requires three distinct families, whole-family bootstrap and
  persistence after dropping each family. Report failed gates and ties.
* Compare the two alpha.10 projection rules and the new locator on the same
  inputs. Stress-test three-group agreement, pooling takahashii with the
  suzukii group, complete ingroup calls, the 16-mer veto plus deletion of all
  134 discovery neighborhoods, and outer individuals. Inspect single-source
  results separately without conferring joint stability.
* Independently test ananassae and elegans placements by mapping two
  outgroup segments 1.4–5.4 kb outside the site back to ingroup assemblies.
  They are disjoint from the 1,200 bp query flanks. Require consistent
  coordinates and orientation and distinguish failure to align from an
  actual discordance. This checks neighborhood, not true allele state.
  Also evaluate agreement with other outgroups without using the tree.
  Such proxy tests cannot certify accuracy; assess errors against simulated
  known truth separately.
