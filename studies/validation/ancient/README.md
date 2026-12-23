# Ancient fragments and a separate untyped indel control

Read the [Chinese results](../../../docs/ANCIENT.zh-CN.md), [detector and simulation](detector.md),
[Dfam checks](profiles.md), [flanking context](context.md) and [indel design](design.md).
All additions are optional. These analyses cannot convert a similarity hit
or an unexplained length difference into a validated TE family.

## Offline replay

Run from the source root, with the validation archive unpacked next to it.
Use Python 3.8+ and new output paths. All study scripts were run with Python 3.12.
The archive contains tabular evidence, projections and compressed PAFs.
No raw assemblies or third-party TE libraries are redistributed.

```bash
set -eu
s=studies/validation/ancient
v=../TEvoX-validation
w=work/replay
mkdir -p "$w"
(cd "$v" && sha256sum -c SHA256SUMS)
python3 -B studies/validation/references/dual.py --replay "$v/dual" --output "$w/dual"
cmp "$w/dual/results.tsv" "$v/dual/results.tsv"
python3 -B "$s/contrast.py" --calls "$v/indels/calls.tsv" --output "$w/base"
python3 -B "$s/contrast.py" --calls "$v/short/calls.tsv" \
    --projections "$v/project-final/calls.tsv" --output "$w/short"
python3 -B "$s/replicated.py" "$v/short" "$v/project-final/calls.tsv" "$w/replicated"
for i in base replicated; do diff -qr "$w/$i" "$v/$i"; done
diff -qr "$w/short" "$v/project-final/short"
python3 -B "$s/summary.py" "$v" "$w/summary.tsv"
for i in summary.tsv summary.json supporting.tsv; do cmp "$w/$i" "$v/$i"; done
```

Each results.tsv includes every split, including those with no support. The
root summary.tsv extracts the focal split only **after** fitting and scores
all retained splits against the reference. A Newick polytomy means insufficient
support. Branch labels are locus bootstrap percentages. supporting.tsv lists
each distinct supporting locus and the outgroup panels in which it is unique.
Overlap between panels is expected. The same genomes and some of the same
loci appear in several analyses. The five ingroup genomes are fixed throughout.

* dual/ contains the separate TE-only study, reproduced with the two exclusions.
* base/ and sbase/ use the ≥80 and 10–79 bp indels from all 15 PAFs.
  The full six-taxon matrix retains missing calls. ingroup_all has five tips.
  veto/ repeats these after extra 16-mer exclusion.
* project-final/ uses separate minimap2 runs (k15, w9) for each of seven
  possible outgroups. indels/ uses long variants, short/ uses short variants,
  veto/ applies extra masking to the short set, match/ tests an alternate
  projection rule. outer-calls/ contains the k11, w5 sensitivity run for
  droAna2 only. Its short, indels and match folders have the same meanings,
  vetomatch uses alternate projection plus the 16-mer veto.
* A panel ending in _observed drops loci with no valid outgroup placement.
  _all also includes loci with an unknown outgroup. In replicated/ require
  at least two called outgroups with no conflicting states. _complete also
  needs all five ingroup observations. _strict adds the 16-mer filter and
  removes all neighborhoods of the previous 134 candidates from _replicated.
  Each tree uses one real outgroup. No synthetic outgroup is constructed.

## From public genomes

Prepare the [six assemblies, 15 minimap2 EQX PAFs and merged BEDs](../orthology/README.md),
[alpha.9 libraries](../references/library.md) and [comparison species](../references/polarity.md).
Use minimap2 2.30-r1287, NCBI BLAST+ 2.16.0, a C++17 compiler and gzip.
All paths below are relative to the repository root. The primary body library is
the same 199,433-sequence panel checked by library_segments.py. The library
database prefix db refers to the 5,126 combined consensus records.

```bash
set -eu
s=studies/validation/ancient
d=work/a10
fly=work/fly
merged=work/run/merged
lib=work/library/results
mkdir -p "$d/bodies"
PYTHONPATH=studies/validation/references python3 -B - "$fly" "$merged" "$d/bodies" <<'PY'
from pathlib import Path
import csv,sys
from library_segments import build
fly,merged,out = map(Path,sys.argv[1:])
labels = build(fly, merged, out/'bodies.fa')
with (out/'bodies.tsv').open('w') as f:
    for bed in sorted(merged.glob('*.bed')):
        with bed.open() as source:
            for c,a,b,key,_,strand,fam,kind in csv.reader(source,delimiter='\t'):
                if key in labels:
                    print(key,bed.stem,c,a,b,fam.upper(),kind,sep='\t',file=f)
PY
makeblastdb -in "$d/bodies/bodies.fa" -dbtype nucl -out "$d/bodies/te"
c++ -O3 -std=c++17 "$s/gaps.cpp" -o "$d/gaps"
for group in indels short; do
    opt=
    if [ "$group" = short ]; then opt=--short; fi
    python3 -B "$s/indels.py" --scanner "$d/gaps" --genomes "$fly" \
      --merged "$merged" --bodies "$d/bodies/te" --library "$lib/db" --output "$d/$group" $opt
    python3 -B "$s/veto.py" --bodies "$d/bodies" --input "$d/$group" --output "$d/$group/veto.tsv"
done
python3 -B "$s/priority.py" "$d/indels" "$fly" "$d/priority"
blastn -query "$d/priority/P09.fa" -db "$lib/db" -task blastn -word_size 7 \
    -dust no -evalue 1 -outfmt 6 -out "$d/priority/blast.tsv"
long="$d/indels/calls.tsv"
short="$d/short/calls.tsv"
bash "$s/outer.sh" "$fly" work/polarity "$long" "$short" "$d/panel"
mkdir "$d/outer"
minimap2 -x asm20 -k11 -w5 -m35 -n3 -s40 -p0.5 -N5 -c --eqx -t2 \
    "$fly/droAna2.fa" "$d/panel/queries.fa" | gzip -1n > "$d/outer/droAna2.paf.gz"
for name in project-final outer-calls; do
    folder="$d/$name"
    mode=score
    paf=panel
    opt=
    if [ "$name" = outer-calls ]; then mode=original; paf=outer; opt=--original; fi
    python3 -B "$s/crossings.py" "$mode" "$d/$paf" "$merged" "$folder" "$long" "$short"
    python3 -B "$s/matching.py" "$merged" "$folder/audit.tsv" "$folder/matching.tsv"
    for group in short indels; do
        python3 -B "$s/contrast.py" --calls "$d/$group/calls.tsv" --projections "$folder/calls.tsv" --output "$folder/$group" $opt
    done
    python3 -B "$s/contrast.py" --calls "$short" --projections "$folder/matching.tsv" --output "$folder/match" $opt
done
python3 -B "$s/contrast.py" --calls "$d/short/veto.tsv" --projections "$d/project-final/calls.tsv" --output "$d/project-final/veto"
python3 -B "$s/contrast.py" --calls "$d/short/veto.tsv" --projections "$d/outer-calls/matching.tsv" --output "$d/outer-calls/vetomatch" --original
python3 -B "$s/replicated.py" "$d/short" "$d/project-final/calls.tsv" "$d/replicated"
python3 -B "$s/contrast.py" --calls "$long" --output "$d/base"
python3 -B "$s/contrast.py" --calls "$short" --output "$d/sbase"
for group in indels short; do
    python3 -B "$s/contrast.py" --calls "$d/$group/veto.tsv" --output "$d/veto/$group"
done
python3 -B "$s/summary.py" "$d" "$d/summary.tsv"
```

## Interpretation and audit

gaps.cpp retains primary EQX alignments with MAPQ 40–254, 94/120 exact
flanking matches per side and no other flanking gap over 12. indels.py
requires one direct edge per cross-state comparison and at least two
genomes of each state. Lengths must be within 20% of the maximum (≤5 kb).
Projection spread is ≤20 bp at both long endpoints and ≤12 bp at cuts,
or ≤3 bp for the short panel. For each same-state pair require a unique
colocated alignment spanning both boundaries by 100 bp and projecting both
ends within 20 bp. All long pairs must have ≥75% global edit identity.
Short variants use a 20 bp annotation guard and additional tandem filter.
Any BLASTn match at E ≤ 1e-8 to either library vetoes the whole character.
veto.py also removes short or exact 16-mer matches to either excluded
family using either strand. An exact word alone cannot identify a family.

For outer projections put 1,200 bases on either side of each actual allele
in a common orientation. Require a primary MAPQ ≥40 crossing with ≥48/80
near and ≥90/160 farther matches on each side. The projected net length
between anchors 12 bases from each boundary must be within 2 bp of zero
or within max(2 bp, 20%) of the median long length. Long-to-long
projections must also match ≥65% of the query body. The main check needs
both lengths represented among passing templates. matching.py instead
requires at least two native templates of the inferred state. All available
crossings passing the flank tests must agree in state, contig and strand,
with endpoint spread ≤8 bp. A duplicate passing primary projection vetoes
that entire outgroup call. For droAna2 mask TE overlap with 20 bp padding.
Other outgroups do not have equivalent annotations. audit.tsv records raw
net length estimates which may be negative for uncertain calls. Only
calls.tsv and matching.tsv contain accepted coordinates.

The 50 kb and 500 kb groups join neighboring events transitively in any
observed genome. A very wide threshold may leave very few components.
For example, only three remain in the full short ingroup panel. Inspect
summary.json under each fit before interpreting the wide bootstrap.
No TE family IDs are assigned to controls.
