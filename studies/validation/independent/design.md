# Independent evidence protocol

Baseline commit 2b7c5cd. Six existing assemblies, merged BED8, the same
whole-genome primary EQX paths, and the same six dm3 liftOver chains.
All six taxa were seen previously. This is exploratory, including the
choice of the focal split, and not a blind test of tree recovery.

- Process every sample and direction symmetrically. Neither branch labels nor
  a reference topology may be used to accept a locus. Existing ordinary
  and strict tables are controls. The ordinary calls are not automatically
  admissible evidence. Reject ambiguous placement, low-complexity repeats,
  inconsistent body/annotation evidence, and reuse of a location. Missing
  observations never stand for absence.
- Exclude an entire locus if a member belongs to DNAREP1_DM or the family
  assignment is missing or ambiguous. Track original family and member names.
  Count unique support only when the placement is unique on all optimal
  trees. Always report all inferred splits.
- Call the focal branch stable only when it occurs in the optimal consensus,
  with at least three uniquely placed events across at least three nonexcluded
  families and at least 70% support in each of 2,000 informative-site, 50 kb
  block and whole-family bootstrap refits (seed 41). Check that removing any
  one further family retains the eligible full-sample split. A successful
  analysis should also report incorrect splits and outgroup dependence.
- Check new empty sites against two independently aligned flanks and quantify
  callability, incompatible flanks, and sensitivity to missing information.
  Never interpret simply keeping fewer placements as a measured accuracy
  gain in the absence of truth. Use a separate locked simulation for endpoint
  accuracy. Freeze its scoring rule and decision function before opening the
  held-out partition. No adjustment after seeing the held-out performance.

## Locked local scorer

Development windows had 79/90 correctly placed cuts and 0/120 false empty
calls on interference cases. The positional comparator uses only the old
residual-length formula on the same noisy endpoints. It omits every other
alignment gate and is not the accuracy of the full previous release.
The following SHA-256 values precede holdout prediction and scoring.

```
b6b340dfb0e5cdc396a4811a5a78e0cf97e94375328ebaad8515eafe1931d9c6  scripts/tevox_junctions.py
bdb0ebcb8f38be6583772099d0a4f315185c13b7b75bd5d779cf9bc14feac1d7  studies/validation/independent/challenge.py
1105aaa6d22cde2c26832fcb4fc9696c6dd12d5898afed84ddd036b122aa64bf  studies/validation/independent/predict.py
```
