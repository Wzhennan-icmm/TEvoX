# 用染色体组装重新筛查

[固定规则](renew_design.md) · [组装信息](../references/assemblies.tsv) · [注释和参考库](../references/library.md)

从头比对 GCA_047112585.1 和 GCA_047116545.1 的全部序列，逐条投影 Gebert 两套组装的染色体 RepeatMasker 注释。使用两物种各六个已核实长度的 Muller 元件。只把对应染色体上的注释作为起点，保留库中未分类片段。两种组装的 N_ 编号各自独立。不能用编号是否一致判断同源。

## 如何判读

1. 在 77,734 条染色体记录中检查长度 60–12,000 bp 的 69,789 条。对同一条主比对做两个方向的投影，要求 MAPQ 40–254，整段覆盖注释与两侧各 1,000 bp。两侧 100 bp 各至少 60 个精确匹配，两侧距断点 500–1,000 bp 各至少 240 个精确匹配。靠近两端的 30 bp 各至少有 15 个精确匹配，其中至少 75% 所推断的偏移在中位数 ±3 bp 内。两物种本体长度相差不超过起始长度的 20%，精确匹配碱基均至少占本体的 60%。此项使用同一全基因组比对，两个投影方向不构成独立重复。两个物种可能重复提名同一片段。
2. 在每份组装上分别提取同向长序列和人工删除本体后拼接的序列，左右各带 1,000 bp。将四条查询独立比对到 dm6、droSim1、droSec1。保留次级命中。两条拼接查询须在同一序列和方向上跨越候选空位，双端偏移不超过 25 bp，切点两侧推回的间隔不超过 15 bp。要求 MAPQ 40–254。另以长序列查询核对保留构型。可信位置竞争、明确异构或大残段不算空位。断点投影及近翼匹配沿用 tevox-locate。未对齐记为未知。
3. 以六个旧组装中的 52,585 条排除家族记录为序列对照，核对 FASTA 摘要与 alpha.12 完全一致。BLASTN 先对全部提名开启 DUST，对尚未否决的提名分三个并行批次关闭 DUST 复查。任一来源同一局部命中覆盖至少 70%、一致率至少 85%、E ≤ 10⁻⁸ 就否决该条提名。在完整的 5,126 条参考中再用 [tevox-relic](relic.md) 排查两物种的共同来源，并使用同一份 116 条排除名单。共同家族、至少两种可信内群空位、无保留构型冲突只是进入复核的条件，还要独立的宿主长翼、外群定向和组装复现。
4. 另加入 TEL122331 的两个新版坐标，作为已知存在长重复嵌套的诊断例。它与重新筛查的分母分开。坐标均为 0 起半开。表中 R 编号依次对应 both.tsv 的数据行，分别保存正反向提名，绝不能直接把行数当作独立 TE 位点数。

## 结果

| 检查 | 提名数 |
|---|---:|
| 通过初始投影 | 1,837 |
| 匹配历史排除区段 | 1,377 |
| 剩余提名中命中库内排除项 | 116 |
| 剩余提名中缺共同合格匹配 | 142 |
| 保留共同来源线索 | 202 |
| 其中有保留构型或冲突 | 42 |
| 其余空位物种不足 | 160 |
| 通过全部初筛 | 0 |

840 条从 yakuba 起始，997 条从 erecta 起始。对侧注释另记在 `other.tsv`，包含全部重叠记录。943 条提名与至少一个对侧注释相互覆盖均 ≥50%，276 条仅有更小的重叠，616 条无重叠，2 条投影到注释范围外的支架。与排除区域的匹配是保守的否决条件，旧片段可能嵌套，不能用这个数推算真实的家族丰度。202 条线索中，32 条最高分来自双片段匹配，只有 3 条唯一指向一份参考。没有一条线索满足空位条件。

独立看所有 1,837 条的构型，在仅使用拼接查询时，8 条提名在至少一个物种满足双查询接合，只有 R001322 同时在两个物种满足。加上完整查询的冲突检查后，仍有 4 条各在一个对照物种满足。它们对应的 8 次完整查询中，7 次未跨断点，1 次无法确定切点，均没有提供正面证据。R000154、R000169、R001546 命中历史排除对照，R000635 被库内排除规则否决。R000154 和 R000635 在其他两个对照物种均有保留构型。

R001322 在 yakuba 与 erecta 的注释分别为 N_127#LTR/Pao、N_86#LTR/Pao。完整 erecta 查询在 dm6 对应 70 bp 的残留跨度，在 droSec1 回收 76 bp 并支持保留构型。两个携带者的 82 bp 和 91 bp 片段分别与旧组装标注为 TART_DV 的 droYak2_105732.merged 和 droEre1_018155 全长完全匹配，详见 `dual.no.tsv` 与 `exclusion_labels.tsv`。该例不具备独立插入资格。未被注释、边界不确定或多拷贝无法区分的片段仍可能漏检。

## 重放

在仓库根目录运行。默认从已保存的跨物种筛查表、原始查询对照命中、候选比对和序列信息已去除的局部比对统计开始。需要复核染色体级投影时，可用 C++17 重新扫描压缩的全基因组 PAF。

```bash
set -euo pipefail
s=studies/validation/multihop
v=../TEvoX-validation/renew
bash "$s/renew_replay.sh" "$v" check-renew
c++ -O3 -std=c++17 "$s/renew_scan.cpp" -o check-renew/scan
gzip -dc "$v/ye.paf.gz" | check-renew/scan "$v/te.bed" | cmp - "$v/both.tsv"
```

若要从原始组装重算，按[参考库流程](../references/library.md)取得 FASTA、原始注释目录及 BLAST 数据库，按[上轮流程](../bridge/te.md)恢复六个旧组装及合并注释。使用 minimap2 2.30-r1287、BLAST+ 2.16.0。检测器所需的 excluded.txt 由[古老残片流程](../ancient/detector.md)生成。路径可按原始文件目录调整。

```bash
d=work/renew
g=work/genomes
fly=work/fly
lib=work/library
mkdir -p "$d"
cp "$v"/{chromosomes.tsv,excluded.txt} "$d/"
python3 -B "$s/renew_bed.py" "$lib/sources/30_fly_genomes/Annotations/TE_annotation" \
    "$d/chromosomes.tsv" > "$d/te.bed"
minimap2 -x asm20 -t1 -c --eqx -p0.6 -N5 "$g"/GCA_047116545*.fa \
    "$g"/GCA_047112585*.fa | gzip -1n > "$d/ye.paf.gz"
gzip -dc "$d/ye.paf.gz" | check-renew/scan "$d/te.bed" > "$d/both.tsv"
python3 -B "$s/renew_overlap.py" "$d" "$d/other.tsv"
python3 -B "$s/renew_db.py" "$fly" work/run/merged "$d/exclusion_labels.tsv" > "$d/excluded.fa"
makeblastdb -in "$d/excluded.fa" -dbtype nucl -out "$d/controls"
bash "$s/renew_map.sh" "$d" "$g" "$fly" "$lib/results"
python3 -B "$s/renew_score.py" "$d" "$d/fit"
```
