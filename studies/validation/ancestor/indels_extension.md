# Supplemental tests after the single-alignment screen

The longest primary multi-control allele observed in that screen was
328 bp. Consider adjacent primary chains in the same query, target and
orientation (MQ 40–254, both lengths ≥650 bp). Initially inspect proposed
crossings within ±200 bp of the query cut. Extend to ±500 bp before
testing gap eligibility. Require target excess 180–12,000 bp before
realignment. Score a separate alignment from each fixed host anchor with
a 64 bp band, +2 exact, −2 substitution and −3 gap per base. Select a
single free target gap by maximizing the total score over query splits,
accepting 200–12,000 bp. Require ≥55 exact matches in both 100 bp windows
and ≥130 in each 200–500 bp window. Verify independently on the third
alignment. Preserve the original carrier and noncarrier requirements.
Do not sum these nominations with the original screen.

Explore plausible terminal structure separately from family discovery.
For each carrier, allow the duplicated segment to straddle the inferred
breakpoint. Require an exact repeated segment of 5–12 bp containing
≥3 bases, in the same orientation in each genome. Look for an exact
internal terminal inverted repeat of ≥10 bp or direct repeat of ≥20 bp
with ≥3 bases and ≥2 bits of trimer entropy, neither longer than one
third of the putative body. Require agreement of the two carriers on
the duplicated sequence and architecture. These are descriptive leads.
Short repeats or a duplication by itself do not establish TE identity.
Report exonic and coding overlap using existing UCSC tracks.
