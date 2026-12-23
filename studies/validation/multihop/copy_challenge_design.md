# Frozen adversarial copy challenge

Exercise the CLI and previous 1,200 bp reciprocal method with the same
minimap2, once, after the unit tests. Seed 481290. 32 independent
sources per class, 50,000 random bases each. Random 280–700 bp body
at center, random strand at target, 1% substitutions in true copies.
No TE biology is generated. Truth is the assigned host, not the highest
sequence score. Keep each entire chromosome separate.

Positive classes: single, near decoy with exact ±1,200 bp and body,
one-sided extended decoy with exact additional 10 kb on one side.
In each decoy case the true chromosome is present but has substitutions
and the decoy is exact, with independently random background elsewhere.
Negative classes: two full exact copies, an isolated local decoy
without the source host, one side disrupted outside 1,200 bp, an N-gap
break at 1,350 bp, and a replacement body of the original length.
Accept only the true chromosome and orientation with both endpoints
within 10 bp. Count any wrong placement as a false call; every negative
must abstain. These are designed ambiguity controls, not estimates of
a natural error rate. No parameter selection from this panel.
