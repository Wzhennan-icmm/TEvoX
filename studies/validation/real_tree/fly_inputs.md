# Drosophila panel for the TEvoX tree validation

From the repository root run

```sh
python3 studies/validation/real_tree/fly_inputs.py work/fly
```

The script requires Python 3, curl for downloads and about 1.3 GB of disk.
It checks SHA-256 on
every raw file before conversion, including cached data. Add `--offline` to
reuse an existing `work/fly/raw/` without network access. The genome manifest
`work/fly/genomes.tsv` names each assembly by UCSC database ID and specifies one
copy per locus. `work/fly/manifest.json` lists the URLs, hashes of compressed
sources and converted files, retained sizes and exclusion counts.

## Data sources and coverage

Assembly labels follow the [UCSC genome catalog](https://api.genome.ucsc.edu/list/ucscGenomes).
Each input is under [UCSC goldenPath](https://hgdownload.soe.ucsc.edu/goldenPath/)
in the corresponding assembly directory. FASTA files use
`bigZips/<assembly>.fa.gz`. RepeatMasker files use `database/rmsk.txt.gz`
except for droSim1 and droYak2, which use `bigZips/chromOut.tar.gz`.
The 12 raw SHA-256 values are pinned in `fly_inputs.py`.

| UCSC | Species | Assembly | Sequences kept / total | bp kept / total | TE fragments |
|---|---|---|---:|---:|---:|
| dm6 | *Drosophila melanogaster* | Aug 2014 BDGP Release 6 + ISO1 MT | 119 / 1,870 | 140,264,371 / 143,726,002 | 33,575 |
| droSim1 | *Drosophila simulans* | Apr 2005 WUGSC mosaic 1.0 | 17 / 18 | 142,405,747 / 142,420,719 | 25,135 |
| droSec1 | *Drosophila sechellia* | Oct 2005 Broad | 606 / 14,730 | 135,517,849 / 166,577,145 | 26,122 |
| droYak2 | *Drosophila yakuba* | Nov 2005 WUGSC 7.1 | 20 / 21 | 168,647,858 / 168,663,877 | 56,171 |
| droEre1 | *Drosophila erecta* | Aug 2005 Agencourt prelim | 342 / 5,124 | 140,238,335 / 152,862,534 | 28,702 |
| droAna2 | *Drosophila ananassae* | Aug 2005 Agencourt prelim | 793 / 13,772 | 200,907,222 / 231,676,663 | 48,201 |

The panel retains 927,981,382 bp across all six assemblies. To limit the cost
of looking up thousands of short scaffolds, each sequence must span at least
10,000 bp. Only the explicit mitochondrial name `chrM` is excluded by name.
Long random and unplaced sequences remain. Original soft masking and assembly
gaps are preserved.

## Annotation rules and interpretation

Only named TE classes DNA, LINE, LTR, RC, SINE and Retroposon qualify. The
first four occur in the selected records. BED has eight columns with the
original RepeatMasker name as family and repeat class as type. Database
intervals are already zero-based and half-open. For native RepeatMasker
output, subtract one from the start and map strand C to minus. IDs use the
assembly and the one-based record ordinal before filtering. Every record is
checked against the corresponding sequence length and strand convention.

The 217,906 retained hits have distinct assembly-specific intervals. Fragments
are kept separately, including overlapping hits and internal and terminal
parts of the same element. A fragment count can therefore overstate the
number of independent insertion events. Annotation libraries and assemblies
differ in age, completeness and nomenclature. For example, DNAREP1_DM is
classified as RC in dm6 and LINE in droYak2. Family labels are carried over
verbatim. Shared insertions must be supported by locus evidence, and a missing
annotation alone cannot confirm absence. This panel evaluates agreement with
known relationships without providing per-insertion truth labels.

## Converted file SHA-256

```text
68d036947b8b2fa1ee737205c98903c20c5320858796bf9bd861ebfec88de5fe  dm6.fa
593d679395860ae7e39389158d9cb535604883d1412960b3505492e49cc63aa1  dm6.bed
93c8d6f8c1019e8263e859c6025a3a54ddc455219f7520bda75b04d68607ca45  droSim1.fa
0febd4486d6ecab564c3de58b6435afef25053cc473d4e7cff9c183e584b2a32  droSim1.bed
303f66dc5dafd20f7dd8699118106a4f864927dab69a8bc74f4b5476e39779ac  droSec1.fa
8ab72d583b5c6f2cf3a18f699ff17bf0bef0734f2d76fe553017fda9b22b073c  droSec1.bed
e0a089956eb5d860b142a3671639fe90a2e71914a9d6737f64064af02da693c8  droYak2.fa
d1764158717b14f9b7e15ca9595cde30e148307770b06a53b896c60946830c5f  droYak2.bed
d8be59501733e465d73c92549acd53b95eef91f8ab4a36d73173c0a760c0db3f  droEre1.fa
b9f7089512a4742027f90cea026a14c06fbbad400ed026a6ddc450535ed7f4ed  droEre1.bed
b7f5706f34f319dd1789cf89df632f34a85fe4fd82cbc95a6ab04d3daed244e7  droAna2.fa
e89b568a83efa966e42f117e134f0f0845d5a0ca327b87a8d0388dca9aba7e1b  droAna2.bed
```
