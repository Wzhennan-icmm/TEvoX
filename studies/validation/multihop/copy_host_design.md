# Independent annotation follow-up

After observing that the first GCA forward placements of TEL122331
landed within much longer Gypsy fragments on different Muller elements,
audit all forward pairs and report reciprocal passes separately. Use
Gebert RepeatMasker coordinates checked against chromosome lengths.
Count union TE coverage in each projected body and in each immediately
adjacent 1,200 bp flank. Record the enclosing annotation when a whole
projected body lies inside one record. For an interpretable native
boundary require ≥80% body coverage, ≤20% coverage on each flank in
both species and the same Muller element. Low complexity or other
RepeatMasker records conservatively count as masked. Do not search
through losses with shifted endpoints.

Where both GCA assemblies have a forward placement, additionally
check the new cross-species EQX whole-genome PAF by the alpha.12
host rule. Require one primary MAPQ 30–254 span, both adjacent 100 bp
with ≥70 matching bp in the corresponding 100 bp and both 500–1,200 bp
windows with ≥280 matching bp. Do not revive candidates vetoed in the
initial assay. Interpret only as supplementary localization diagnostics.
