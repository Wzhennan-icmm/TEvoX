# Secondary comparison after the first five development regions

This comparison supplements the [fixed primary analysis](estimator.md).
The initial implementation is recorded in commit `a1539ed`. After observing
chr1, chr3, chr5, chr7 and chr9, we saw a split with three locally supporting
quartets and no local conflict excluded because one distant tip had no
informative vote on chr7. We tested one additional rule on these five
development windows. The design below was fixed before the even-chromosome
and Drosophila results were available. Report the secondary results even
if they are worse.

- Use `--method quartet --quartet-coverage groups`. The only change
  is which representation is required for **local** support. Use the strict
  consensus **before** bootstrap contraction. For each side of a branch, form
  one group per maximal proper subtree, plus one for each remaining singleton
  tip. The supporting local quartets collectively must represent every
  such incident group. A fully binary edge has four groups. A polytomy can
  have more. Find the groups from scratch within every resample.
- The three-vote floor, the consensus, the local margin, the bootstrap
  and all state filters are unchanged. This can allow an already grouped
  clade to be represented by one member on a different split. It can also
  transmit an error in another part of the consensus. Keep the all-tip
  rule as the default for quartet inference. Neither rule is permitted
  to resolve a tie in the optimum or a completely unplaced tip arbitrarily.
- Compare all three results on every original panel. Recheck the same
  synthetic controls. For the secondary estimator repeat the sensitivity
  analysis on each pooled panel and each regional result with 60–80%
  support. No alternative threshold, taxon exclusion, or re-rooting is
  selected on the confirmation data.
- SHA-256 of the extended modules, retaining the original defaults

```text
928be7ccfa0e8e0b182edb2a7c466b43127a10ae1d612299ecee034d8e16b5ac  tevox_tree.py
ccd72044f1855572bbd581d3dc8d0375b39554d38d7e5e1662fbbe0fce7e7cdb  tevox_quartets.py
bfd3814cda0965bfec971eefd5b337ee79e17285cd5ad53dd106e6a7d6245723  tevox_nj.py
```
