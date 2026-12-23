# Independent confirmation after the first challenge

The first run revealed a high error rate on local-window decoys. Every
subsequent run on those initial loci is post hoc. A second method requiring
distal corroboration was proposed after examining this error category.
Freeze the following before inspecting any results for that selector.

1. Validation set B repeats the original simulation with seed 380513 and
   newly drawn sequences, placements, orientations and template states.
   The same design, endpoints, denominators and scoring thresholds apply.
2. Validation set C is a harder transfer test, seed 1218347. The GC range
   becomes 25–65% and effective substitution probabilities are 11%, 17%,
   23%, 29% before local rate modifiers. The four length bins remain fixed.
   For partial copies and window-only decoys, independently sample the
   left and right copied widths from 150–750 bp, to cover longer conserved
   windows. Other controls remain unchanged. The resulting uncertainty is
   intentional. Estimate the error rate even if the new method fails.
3. Each validation set includes 1,536 loci. Map actual queries to the new
   assemblies, independently for both seeds. Compare the two old rules,
   initial new locator and optional distal corroboration at each seed,
   plus the two-seed run of each new method. Main inference concerns the
   distal method on B, alongside performance on C. Report the same paired
   locus bootstrap as before and include the distal vs. initial method.
4. No tuning on either validation set. Recover the initial dataset with
   its original SHA-256 manifest before proceeding. Any subsequent change
   informed by B or C remains exploratory and must be reported as such.
