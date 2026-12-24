# Secondary host pairing check

Motivation came from the first spike experiment. Freeze this optional
mode before scoring any second spike panel. Keep all primary statistics
separate. In this mode replace matching product names by a mandatory
one-to-one gene pair from reciprocal longest-CDS matches. Both products
must still be named and non-TE. Retain all alignment, overlap and splice
rules. Suppress pairs containing any gene warned by the original library
screen or the current transcript panel. Use the existing transcripts_rbh
score and thresholds without modification. On real references report any
mask change separately. Do not modify primary search results or rescore
phylogenetic character support from this sensitivity check. Compare both
modes once on 48 new disjoint genes with seed 21918317, including every
failure and both control arms.
