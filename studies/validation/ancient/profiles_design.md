# Curated DNA profile cross-check for ancient TE fragments

Use the Dfam curated models returned for taxon 7215 and its ancestors and
descendants. Include non-TE records, satellites and the two excluded groups in the
search. Fix the family names, accessions, versions and checksums. Check against
the Dfam 4.0 curated EMBL release. Both scans cover both DNA strands.

* Screen the entire alpha.9 library query panel with nhmmer's normal filters.
  Repeat for the 14 priority loci, their mapped replicas and shuffled controls
  with relaxed filters F1 = 0.3, F2 = 0.03 and F3 = 0.003.
  Keep composition correction on. Use the same conservative search size of
  1 Mb per strand for both searches, above the total target sequence size.
* Keep local matches at E ≤ 0.01. For strict support require a single hit
  spanning ≥60% of the candidate, a score at least the model GA threshold,
  and E × model count × 2 ≤ 0.05. Never multiply evidence from correlated
  assemblies or across species. Report raw as well as strict results.
* Only consider identical versioned TE models seen in both original species
  and both new assemblies per species in the same scan. Require a common
  aligned model interval ≥50% of the shortest model span. Exclude
  DNAREP1, DINE-1, INE-1 and TART names, and flag models that strictly
  match a historical excluded-family control. Any candidate passing these
  tests still needs an independent boundary and off-locus check and
  validated polarity before use in a TE tree.
* Annotated, self and shuffled targets are diagnostic controls. Neither
  profile matches nor eligible models automatically count as named independent
  TE families. A profile miss leaves origin unconfirmed.

Three Dfam records without GA remain eligible for reporting only.

### Separate exploratory check

After the empty priority scan run HMMER hmmsearch --max without heuristic
filters on the two focal candidates and their existing shuffled controls.
Explicitly test both strands and reduce exact duplicate sequences for speed.
Summarize the highest single-domain bit score per isolate and best common
model by the weaker of the two original carriers. The Dfam E-value calibration
and gathering thresholds are for nhmmer. This extra ranking is diagnostic and
cannot promote a locus, regardless of score.

### Untyped indel veto screen

Run a separate exploratory veto scan on the long allele of each candidate
in both the ≥80 bp and 10–79 bp indel panels. Use the relaxed priority
filters on both panels and fixed search size -Z 1, and mask a whole locus
in sensitivity analysis if any carrier has any model with E ≤ 0.01.
Keep excluded and non-TE profiles in this veto. This deliberately broad
screen cannot type a locus or certify absence of a TE, especially at very
short lengths.
