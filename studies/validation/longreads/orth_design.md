# Fixed expanded-host audit

Keep the 15 alpha.21 representatives. Mark the two revised exon overlaps.
Use both the long allele and an excision retaining one of the two identical
target words. Define the two native cuts as the midpoints of these two
copies. Include the origin assembly as a coordinate control. Keep distinct
assemblies of the same species separate but count a species at most once.
Screen the second yakuba GCA and droYak2, both erecta GCF/GCA and droEre1,
santomea, teissieri and orena, plus dm6, droSim1, droSec1 and the nine
previous distant groups. Use the denser minimizer settings from alpha.21.

Each independent arm is 1,500 bp. Require unique MAPQ >=30, >=500 paired
positions and >=75% identity over aligned columns. Require both arms in
the same order, orientation and contig, compatible with the unique long
or excised spanning match. Demand >=30 proximal matches of 48 per arm.
A short center must cross the two nearest sets of 12 positions continuously
and preserve its target word. A long allele needs the same continuity at
both junctions, both target words, size deviation <=10 bp and >=80% of
the body identical. Check both observed host arms independently in reverse
against the full source genome, without providing expected endpoints.
Retain original alpha.21 return thresholds and report mutations separately.
Keep failed and competing evidence, and report any alternative register or
nested context as exploratory. Never promote an unresolved site to an empty
site. No automatic tree update.
