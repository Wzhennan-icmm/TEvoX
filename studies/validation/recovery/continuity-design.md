# Directed host recovery, alpha.19

This is a new conditional localization diagnostic. It cannot call an allele.
The alpha.18 test and candidate intervals remain intact. Alpha.18 real landmarks
and simulations are development material. Before evaluating new simulations:

* Require at least two distinct species as donors. Use 72-base arms (+12
  spare bases), semiglobal with match +2, mismatch −2 and gap cost 5+length.
  No gap is permitted within the last eight columns at the proposed junction.
  Maximize the second-highest L+R+min(L,R) over positions. Resolve a tie to
  the left in the oriented string and report all positions within four points
  via their extremal coordinates. Reject spans >6 or competing peaks outside
  ±6 within eight points. Each supporting donor must score at least 18 on
  both arms. Require 6/12 or more exact matches each side, at least 14/24
  overall, in those same two donors.
* Independent peaks use second-highest left and right scores. Require both
  within six and total independent gain over the common position ≤10. Move
  donor cuts ±12 and require shifts within four of expected. Repeat the fit
  with up to 216 bases on each side and reject changes >6. Narrow windows
  have correspondingly less evidence. Compare the second-best donor's direct
  match count at the fitted cut (32 bases each arm) with maxima over all
  possible positions after shuffling complete six-base blocks. Require 0.05
  after multiplying the plus-one tail by the total number of target windows.
* Compare the frozen rules to alpha.18 on exactly the historical targets and
  controls, extending the donor context only. Report ±2 bp accuracy and false
  local reviews. For an independent challenge use seed 193371 and 48 paired
  targets (12 per divergence 25/30/35/40%). Three donor species diverge by
  4%; one background has 60% AT. Include local 1–3 bp indels outside ±36 bp.
  Pair each intact site with a 54 bp insertion, complete duplicate, central
  24 bp replacement, and unrelated target. Report all conditions separately.
  No post-hoc tuning on these data. Historical markers were chosen for long
  reciprocal alignments. They overrepresent conserved sequences.
