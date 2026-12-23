# 双侧定位与旧版负链坐标复核

`tevox-locate` 在长度多态位点比较多个来源。F 表示中间片段，J 表示两端近接，二者都没有预设祖先方向。未知、冲突、低质量和重复位置不会写成 J。输出不改变 TE 注释。

## 发现的坐标问题

alpha.10 研究脚本 `crossings.py` 用正链查询区间的起点追踪所有 EQX CIGAR。负链查询两端裁剪长度不等时，CIGAR 起点应为 `qlen − qend`，终点应为 `qlen − qstart`。例如查询长 2,420 bp、正链区间 [200, 2,120)，反向追踪应从 300 开始。直接从 200 开始会错读中心缺口，还可能把相邻位置当成断点。新命令直接使用正确的方向。旧研究脚本保留供历史重放，[独立对照](locate_fixed.py)只在临时内部数据流中更正负链偏移，无其他规则改动。

原始外群 droAna2 的短位点数如下。旧 cross 要求长短模板都通过，旧 matching 要求两份匹配目标构型的模板。前两种为[历史重放](locate-summary.tsv)，中间两种为[更正坐标对照](locate-summary-fixed.tsv)。

| 种子 | 旧 cross | 旧 matching | 更正 cross | 更正 matching | 新局部 | 新远翼 |
|---|---:|---:|---:|---:|---:|---:|
| k15，w9 | 4 | 7 | 15 | 16 | 33 | 9 |
| k11，w5 | 7 | 17 | 17 | 24 | 31 | 12 |
| 两次定位按来源合并 | — | — | — | — | 43 | 16 |

七个外群合计，1,733 个短位点的 k15 旧 cross 有 545 次外群观测，更正偏移后有 1,108 次。新远翼方案在 droAna2 用双种子，其余六种用 k15，共有 1,048 次，其中 155 次 J。与更正 cross 重叠的 670 次和与更正 matching 重叠的 625 次在构型、方向、染色体和两端各自 ±8 bp 内一致。17 个长位点在新远翼方案共获 10 次观测，全部为 F。重复观测同一位点不会产生额外字符。原来部分低覆盖源自坐标错误。两种更正对照、局部和远翼模式的结果均保留，便于区分覆盖率与定位可靠性。

## 新筛选规则

* [最初冻结的局部规则](locate-design.md)只接受双侧跨界主比对。对断点两侧各第 5–20 个碱基中精确匹配的位置逐一推算边界，取中位数。若投影过于分散，或局部长度与两种构型均不符，则保留未知。F、J 均需至少一份本构型模板和至少两个不同来源的支持。重复种子不会增加来源数；同一来源在同一轮的重复合格主比对、方向冲突、多个位置或两端任一离散超过 8 bp 均否决调用。
* 初轮模拟中截取中心窗口形成的诱饵暴露出局部规则的局限。随后冻结[额外远翼检查](locate-distal-design.md)。超过 500 bp 的两侧都要有与中心相容的定位，至少涉及两份来源。允许远翼来自独立主比对，所有合格远翼要与近端落在同一染色体、相同方向及正确侧，推算坐标误差不超过 250 bp。若存在相互冲突的远翼则否决。详见[独立模拟](blind.md)。新命令默认执行这一步，可用 `--allow-local` 重放局部模式。
* droAna2 的全部调用继续排除与合并 TE 注释在两端 20 bp 内相遇的情况。其余六个外群没有等效 BED。局部查询和远翼仍来自同一批比对，不能视为独立测序证据。另用更长、互不重叠的序列反向定位时，应单独记录结果。
* 以全部来源的候选为分母，不放弃反对证据。若一个高质量跨界主比对给出无法解释的长度或中心锚定不稳，整个目标位点会被保守过滤。较低质量或次级的跨界竞争位置只能否决，不能计入支持。审计表中未判定的原始边界估计可能缺失或倒置，只有 `calls.tsv` 是可用坐标。

## 五内群留一

以五个已知内群基因组逐个作目标。每轮同时隐藏该目标的全部查询、构型和坐标，长等位代表长度只由其余来源计算。用相同的 k15 映射测试六种规则。成功需目标构型、染色体、方向均正确，起点、终点分别与历史直接比对的代表坐标相差不超过 8 bp。每行的分母为 7,701 个短位点基因型或 80 个长位点基因型。[分层结果](locate-holdout.tsv)还报告两端偏差均 ≤2 bp 的数量。

| 方法 | 短片段恢复 | 短片段误判 | 长片段恢复 | 长片段误判 |
|---|---:|---:|---:|---:|
| 旧 cross | 5,379 | 3 | 34 | 1 |
| 旧 matching | 1,664 | 8 | 16 | 0 |
| 更正 cross | 6,783 | 3 | 50 | 1 |
| 更正 matching | 2,128 | 0 | 27 | 0 |
| 新局部 | 6,708 | 0 | 51 | 0 |
| 新远翼 | 6,425 | 0 | 47 | 0 |

新远翼恢复 83.43% 的短片段，另有 1,276 条未调用。更正 cross 恢复 88.08%，有一次位置或方向错误和两次端点偏差过大。这里的基因型来自同批基因组两两比对，预先筛选了能跨界定位的样本。留一后若一种构型只剩一个来源，旧 matching 无法用该构型的两个模板复核。故这里衡量的是有条件的重定位能力，不能推断远缘外群的真实准确率。

## 命令与重放

用法示例，需 Python 3.8+。

```bash
python3 scripts/tevox_locate.py --templates templates.tsv \
  --paf outA=outA.paf.gz --paf outB=outB.paf.gz \
  --mask outA=outA.bed --flank 1200 --output work/located
```

`--templates` 为可重复的制表符表格，必需列为 `locus_id`、`genome_id`、`start`、`end`，可选 `mask`。有 mask 列时仅取值为点号的记录。坐标从 0 开始、右端不含。J 的两端相等，F 长度至少 10 bp。输入的每个位点需同时包含 F 和 J。PAF 查询名必须与 `locus_id.genome_id` 对应，模板须已按共同方向排列，查询序列包含本等位片段和两侧等长序列。建议以 minimap2 的 `-c --eqx` 生成主、次比对并保留竞争者。可重复 `--paf` 提供同外群不同种子结果或多个外群。可重复 `--mask` 为各外群提供 BED。输入表、PAF、BED 均可使用 gzip。默认每侧 1,200 bp，远翼模式至少 620 bp。

每个目标每个位点在 `audit.tsv` 中一行，记录去留及原因。合格跨界比对在 `spans.tsv`，外侧投影在 `distal.tsv`。输出 `calls.tsv` 中 `sources` 按来源去重，`strong` 表示长、短模板各至少有两个来源。该标记只反映来源构成，不能解释为统计概率。

从仓库根目录重放。下例中 `v` 是解压后的 alpha.10 验证包，`m` 和 `fly` 如 [alpha.10 输入准备](../ancient/README.md)。重新映射留一实验使用 minimap2 2.30-r1287，已存有五份留一 PAF 时可跳过查询提取和比对。所有脚本均使用新输出路径。

```bash
set -eu
s=studies/validation/outgroups
v=work/alpha10/TEvoX-validation
m=work/run/merged
fly=work/fly
w=work/alpha11
bash "$s/locate.sh" "$v" "$m/droAna2.bed" "$w"
python3 -B "$s/locate_fixed.py" "$v" "$m" "$w/locate-fixed"
python3 -B "$s/locate_fixed.py" "$v" "$m" "$w/locate-fixed-k11" --original
python3 -B "$s/locate_compare.py" "$w" "$w" "$w/locate-summary-fixed.tsv" --fixed
mkdir "$w/query"
python3 -B studies/validation/ancient/crossings.py extract "$fly" "$w/query" \
  "$v/indels/calls.tsv" "$v/short/calls.tsv"
bash "$s/locate_holdout.sh" "$fly" "$w/query/queries.fa" "$w/locate-holdout"
python3 -B "$s/locate_holdout.py" "$v" "$w/locate-holdout" "$w/locate-check-all"
cmp "$w/locate-summary.tsv" "$s/locate-summary.tsv"
cmp "$w/locate-summary-fixed.tsv" "$s/locate-summary-fixed.tsv"
cmp "$w/locate-check-all/summary.tsv" "$s/locate-holdout.tsv"
python3 -B tests/test_tevox_locate.py
```
