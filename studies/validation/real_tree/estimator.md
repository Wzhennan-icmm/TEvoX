# Estimators fixed for confirmation

The planned comparison in [design.md](design.md) uses this exact configuration.
The first two development windows inspected were chr3 then chr1. There was
no access to even-window or fly topology results at this point. No branch
or taxon-specific exception is allowed. Keep the panel order in the design
(ascending chromosome numbers within each partition).

- Report both pooled partitions and each 5 Mb window. Count the changes
  in recovered and conflicting splits separately, with a denominator of
  four reference splits per window. Count ties, improvements and losses
  across windows. The ten windows per partition share the same species
  tree. These are regional replicates, not ten independent species trees.
- Use alpha.4 Jaccard NJ and the alpha.5 strict maximum agreement consensus
  on four-taxon insertion patterns. A winning pattern needs at least
  three observations and a strict plurality. Local support must exceed
  local opposition and span all tips. Refit at each locus resample. Both
  methods keep support of at least 70% over all 200 replicates with seed 17.
  No exception for sparse data. Use all default eligible projected calls.
- Use exactly one fly panel. No locus level truth is available for
  either group. No reference topology is passed to the tree engine.
- The following SHA-256 values identify the comparison.

```text
6e53263c2cb5a001b3963aa6478b7985a4e4f9a9efbad6dd599f3235e7bb7776  design.md
cca01650599c255a508295e5d73a5ed1837f013e33d77f148b2c068380e977b0  alpha.4/scripts/tevox_tree.py
838df96def549a28a5db4076e081e242143614d767d461669d424d239038e503  alpha.5/scripts/tevox_tree.py
15c4e4a2222a1dc309653580d241631f71db0c478eda7db6a2c0b321dd77107b  alpha.5/scripts/tevox_quartets.py
bfd3814cda0965bfec971eefd5b337ee79e17285cd5ad53dd106e6a7d6245723  both/scripts/tevox_nj.py
```
