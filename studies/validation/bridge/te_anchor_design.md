# Host flank cross-check

Follow-up after looking at the first relative (santomea), which had
no two-carrier full calls. Do not change the scoring arms. Audit all
597 old candidate TE pairs against the existing droYak2 to droEre1
whole-genome EQX PAF. This reuses inputs to the old graph, so it is
a dependence check, not a validation sample.

After correcting orientation, both adjacent 100 bp flanks must have
≥70 exact aligned bases falling in the same 100 bp of the other
assembly. Each nonoverlapping 500–1,200 bp window must have ≥280
exact matched bases in the corresponding interval. Use one primary
MAPQ 30–254 spanning alignment to the expected scaffold and both
intervals. Report multiplicity. Matching only the body of a TE or
the same library reference does not establish these conditions.
