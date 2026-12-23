# 利用既有全基因组比对复核 droAna2 位置

[预设判据](genome-design.md) · [跨位点比对汇总](genome-summary.tsv) · [追加区间核查](genome-context.md) · [区间统计](genome-regional.tsv)

**旧版与新增位置均缺乏足够的长链断点回证。** 这项检查使用单独生成的全基因组比对，未参与本版候选取舍。它和局部搜索共用基因组与 minimap2，无法提供独立生物学真值。所有分析以 droAna2 的 47 个位点为分母，同一位点的不同模板不累加。

## 断点检查

逐一比较所有未遮盖的原始内群模板，共 211 个位点与物种组合。对照输入为 dm6、droEre1、droYak2、droSim1、droSec1 各自作查询，droAna2 作目标的原有全基因组 PAF。保留任意跨过源区间的比对，不根据预测的目标坐标筛选。按 CIGAR 恢复两翼的逐碱基对齐关系。正负链独立换算为目标组装的 0 起点半开区间。

要求主比对 MAPQ 为 40–254，源与目标跨度各至少 2,000 bp，在源区间两侧各延伸至少 250 bp。每侧距离切点 100–250 bp 处至少 60 个完全匹配碱基，0–40 bp 处至少 12 个，后一窗口中至少 75% 的偏移集中于中位数 ±3 bp。用近翼中位偏移分别投影左右端。任一合格投影方向或序列不一致、或任一端超过 50 bp，均记为冲突。端点差取每个位点全部合格投影两端绝对差的最大值。

| 记录 | 位点 | 任意跨越 | 通过长链回证 | 无合格覆盖 | 冲突 | 可报端点差 |
|---|---:|---:|---:|---:|---:|---|
| 上版 | 12 | 1 | 0 | 12 | 0 | 无 |
| 新增 | 35 | 0 | 0 | 35 | 0 | 无 |

取消跨度及远翼要求后，仅上版 S169798 通过。droEre1 和 droYak2 的两段较短比对均投影到 scaffold_13088 的 [390705, 390717)，方向为负，两端差均为 0 bp。但两个比对的最小跨度只有 986 和 987 bp。新增记录全部没有跨断点的旧比对，因此**无法从该对照估计新增位点的端点误差或准确率**。零冲突也不能证明准确性。旧比对已关闭次级输出，不适合排除所有竞争拷贝。

## 区间级追加分析

看到跨越证据稀少后，另做以下探索性检查。每份内群模板在两侧各取距区间最近的高质量主比对，源与目标跨度均至少 500 bp，距切点不超过 100 kb。选择过程不读预测位置。两侧需指向同一目标序列和方向且顺序合理，目标区间宽度与源区间相差不超过 2 kb 或源区间宽度的 30%，取较大值。并列、断链和不兼容的区域保留未决。检查预测区间是否完全落在合格的夹定区域内，任一有效区域不一致均记为冲突。

| 记录 | 落在区域内 | 其中至少两模板 | 无可用夹定 | 冲突 | 区间宽度中位数 | 插值差中位数 |
|---|---:|---:|---:|---:|---:|---:|
| 上版 12 | 7 | 6 | 5 | 0 | 49,976 bp | 1,170 bp |
| 新增 35 | 23 | 18 | 12 | 0 | 80,998 bp | 1,415 bp |

每个位点先取全部可用模板中最大的区间宽度、最大的线性插值端点差，再分别取中位数。新增位置中最大的插值差达 13,436 bp。这个检查只能支持大致区域一致。插值对物种间局部长度变化敏感，不能用于报告断点误差、确认空位或认证 TE 插入。未对预测或物种树进行任何回填。

## 复核与重放

在源码根目录执行。精简包的 sources.tsv 记录 5 份全基因组 PAF 的 SHA256。spanning.tsv 保存所有跨越的比对及 CIGAR，nearby.tsv 保存可选的邻近比对及位置。fit/projections.tsv 为跨越记录，fit/audit.tsv 和 context/regions.tsv 逐位点列出判定，context/anchors.tsv 对应各原始查询及原始 PAF 行号。

```bash
s=studies/validation/ancestor
python3 -B "$s/genome_test.py"
bash "$s/genome_replay.sh" ../TEvoX-validation/genome check-genome
```

若拥有原始 PAF 和输入表，可从头提取。原始五份比对使用 minimap2 2.30-r1287 及 `-x asm20 -c --eqx --secondary=no -t 1`，先给 droAna2.fa 再给各内群 FASTA 文件。用 alpha.13 的两个模板表及 stage2/calls.tsv 核实上版位置，使用本版远缘阶段的 combined.tsv 核实新增位置。

```bash
s=studies/validation/ancestor
prior=work/alpha13
data=check-new
pafs=work/fly
python3 -B "$s/genome.py" extract "$prior"/inputs/{short,long}.tsv \
  "$prior/chain/stage2/calls.tsv" work/real/combined.tsv "$pafs" "$data"
python3 -B "$s/genome_context.py" extract "$data" "$pafs"
python3 -B "$s/genome.py" score "$data" "$data/fit"
python3 -B "$s/genome_context.py" score "$data" "$data/context"
diff -qr ../TEvoX-validation/genome "$data"
```
