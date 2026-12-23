# Annotation-free ascertainment of long alleles

Before discovery, scan the six existing primary alignments of dm6,
droSim1 and droSec1 against each of droYak2 and droEre1, accepting
MAPQ 40–254 and compound gaps (≥45 bp net, 12 kb ceiling, ≤15 bp
residual). Require both inner and outer flanks and recheck the same
interval on the independent droYak2–droEre1 alignment. Reconcile
the carrier boundaries across all three query species. Keep leads
supported by only one species for family discovery but never promote
them as insertion evidence. Require ≥2 concordant noncarriers for
the primary set, an independent assay for competing copies and
multiple outgroup groups supporting absence before polarization.
Mask assembly uncertainty and any historical DNAREP1_DM or TART_DV
overlap on carriers or empty sites. Check body alignments against
the historical exclusion library with and without DUST. Treat
untyped long alleles as diagnostic indels, allowing ancestral
retention and single deletion on the competing branch.
