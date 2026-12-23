# Post hoc long alignment comparison, alpha.14

Run separately from inference on every droAna2 endpoint. Split prior calls
and additions using alpha.13 stage 2. Inspect all unmasked original
templates from the five ingroup assemblies. Use the previously computed
whole-genome primary EQX alignments against droAna2. No labels or calls
are selected by agreement. These alignments and the focal procedure share
genomes and minimap2. This comparison is not ground truth.

Primary comparison requires a primary MAPQ 40–254 chain spanning at
least 2,000 query and 2,000 target bases that extends at least 250 query
bases on both sides. On each side require 60 exact bases at 100–250 bp,
12 at 0–40 bp, and at least 75% of the latter projecting to offsets
within 3 bp of the side's median. Compare both independently projected
cuts on the oriented target, without conditioning on its location.
Call positional support when contig and strand agree and both endpoint
differences are at most 50 bp. Flag any conflicting projection and report
non-covered endpoints separately. Report exact and 5 bp agreement,
including maximum errors across multiple templates. Also report any
spanning alignment irrespective of quality and a sensitivity comparison
without the 2 kb minimum or distal-window requirement. Do not use that
comparison to upgrade the primary counts.
