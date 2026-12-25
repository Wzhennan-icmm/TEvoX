# Independent short-read assay of the same pooled sample

Use all SRR12340897 read pairs. Withhold the PacBio reads and calls from
scoring. Screen the seven prespecified comparison loci using exact 21-mers
unique to host arms in the complete native assembly in either orientation.
Use both native and excised contexts. Check each junction separately.
Require a 151-base read covering ≥25 bases on either side with ≤3 mismatches
and a margin of ≥5 mismatches over the other state. At short junctions
require independent unique words on both sides. At a long junction require a
unique word in the outer host and support for the adjoining body. Remove
conflicting fragments, collapse identical starts, require both orientations
and ≥3 distinct observations per junction. Long-state evidence requires
both the left and the right junction. A pair is never counted twice within
a junction. Read counts are conditional on the probes and the sample.
Keep the two platforms separate. Report noncanonical and missing states
without upgrading them to an assembled alternative.
