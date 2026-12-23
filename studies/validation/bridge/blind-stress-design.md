# Exploratory long-window stress test after the algorithm freeze

The C panel's longest isolated central decoy extends 890 bp per side.
The new outer-quarter rule tests for an anchor reaching 900 bp on one
side, so C cannot by itself measure resistance to still longer segmental
duplications. This extra diagnostic is separate from the fixed comparison.

Use the 256 callable loci of simulation C. Replace each true target with a
single decoy retaining its central allele and 700–1,150 bp of its immediate
homologous sequence on either side, drawn independently and uniformly with
seed 309581. Replace the remaining context with random DNA. Keep the same
original and bridge templates for these loci. Run the frozen baseline,
direct-only, bridge-only and combined detectors without adjustment.
Count accepted decoys in three strata according to whether neither, one or
both homologous flanks extend at least 900 bp. All calls are undesirable by
design. This tests local evidence alone, excluding any full-genome return
tests, and supplies no estimate of sensitivity or real-world specificity.
The parent loci also appear in C, so the test is not an independent panel.
