# Exploratory distal-return stress control

Run after freezing and scoring the local detector. Test the same 256 callable
synthetic C loci and their 256 central-window decoys. Retain the original
forward predictions, including abstentions. No threshold changes. This
conditional experiment adds distal sequence only for verifying the returned
windows. It does not constitute a newly blinded orientation or first-leg test.

* Preserve the centered ±1,200 bp windows of the four original templates,
  positive targets and decoys, shifting coordinates for the added context.
  Preserve each target strand. Add a 200 bp spacer per side. Independently
  generate two 4,200 bp background sequences per locus (seed 3284907).
  Mutate each template background at its own rate drawn from 2.1–6.5%.
  Mutate the positive target at the C nominal rate, retaining the small
  conserved segments of the original simulation. No rearrangements or
  competing distal homologs. Do not give synthetic species a tree.
* Extend each decoy twice for two paired negative controls. Randomize both
  outer backgrounds for one copy. For the other, retain one homologous
  background chosen at random and randomize the other. Each context is a
  separate target. Reuse exactly the same local allele, calls and decoy
  window lengths for both controls. Align neither target back to the other.
* Apply the unmodified tevox-reciprocal defaults to the combined bridge
  method's existing calls against the four original assemblies. Count
  returned calls per arm, with all 256 original loci in the denominator,
  and report false J and F separately on the two decoy arms. This is the
  original-source return only, not the extra intermediary return test.
  Recovery is conditional on this simplified model of linked flanks.
  A duplicated neighborhood extending through both return windows could
  still pass, and the negative arms are overlapping stress tests.

After reviewing the combined method's returns, run a secondary matched
comparison using alpha.11 local calls, the identical synthetic background
files and identical tevox-reciprocal settings. Limit the positive arm to
the same C callable subset. The three baseline false positives at the
other C loci are outside both versions of this diagnostic. Keep the
original primary comparison unchanged.
