# Additional disjoint chromosome panel, fixed before extraction

The old 96 alpha.19 sites have already been examined. Sample new droAna2
proxies before any further comparison. Use graph SHA-256
7f9f5d0e4d4598a9218ddb66fc65043051a55e704fa8f5b95eb6359d35c5371d.
Keep the alpha.19 grid, alignment criteria and dm6/droSim1/droSec1
sources. Require 100 kb separation in dm6 both from the first panel
and earlier selections, each chosen target more than 600 bases from all
other target cuts on that same droAna2 contig. On each of chr2L, chr2R,
chr3L, chr3R take up to 12 difficult anchors (40–51/72 matches), then
up to 12 unfiltered anchors. Rank using SHA-256('blind21:chrom:position').
Displace the true cut from the center by a hidden offset in 216..264
based on SHA-256('cut21:chrom:position'). The sample key will be a serial
number. Preserve the 48-base disruption and bridge generation procedure.
Include alpha.19 continuity and all 3 graph modes. No point excluded for
a missing bridge. Count local review of exact and wrong points and false
local transfers as in the older panel. No orthology or clade assessment
from these proxies.
