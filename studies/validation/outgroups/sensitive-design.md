# One additional sensitivity check

Before this run, the 16 ananassae calls (10 with reciprocal support) were
known. Run only the single k10 arm in sensitive.sh on the same queries,
genome and mask. Use the unchanged default distal and reciprocal rules.
Compare loci gained and lost, states J/F, conflicting states, displaced
placements (>8 bp on either boundary or different strand/contig), and
return statuses to the k15+k11 baseline. Report short and long separately.
Do not merge the new calls into the study, tune parameters or select a
preferred result. Reciprocal support checks neighborhood, not allele truth.
