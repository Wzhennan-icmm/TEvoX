# Priority intervals and TE reference screen

Apply the same alignment settings to the 14 previously selected intervals
in the original and available projected assemblies. Preserve all HSPs at
E ≤ 0.001 under BLASTN with DUST enabled and word size 7. Require E ≤ 1e-8,
identity ≥ 70% and aligned query span ≥ 60% within a single HSP, as in the
previous public library check. Repeat without DUST as a sensitivity check.
Never pool HSPs across different references. Both carriers must pass for
the same reference or named subfamily, with a separate nonlocal-copy check,
bilateral orthology, and a validated absence before treating the event as
a possible shared insertion. Shared class only, species-specific library
index, and missing or ambiguous names do not identify a family. Exclude
DNAREP1_DM, DINE-1 and TART-related labels. Report hits to any unclassified
references too. Same-assembly library hits can be circular, so do not count
them as independent validation.

Run controls on 50 sampled annotated fragments per species and category
(DNAREP1_DM, TART_DV and other labels), in the same length range as the
historical queries and with no ambiguous bases. Also check one self-query
per library and a deterministic base shuffle of each original candidate.
These are diagnostic checks only. Old annotations are fallible, so fragment
recovery is not an estimate of sensitivity against ground truth.
