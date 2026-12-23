# 远侧回比与局部顺序复核

[事先记录的规则](return-design.md)仅检查候选位置的远侧邻域。使用同一组装的其他片段可以发现错误定位、局部重复或重排。它不能证明中间片段的起源，也不能把未对齐解释成空位。

## 比较口径

反向查询使用外群原始正链，分别取断点以外 1.4–5.4 kb 的左右两段。前向查询只取 1,200 bp 两翼。与 alpha.11 使用同一组 minimap2 2.30-r1287 参数、4 kb 整段判据和两端方向关系。每个实际内群来源需两侧均回到预期邻域才算一对。支持要求至少两对，任何一侧明确冲突都会否决。无法比对或位置竞争仅作未决。相同位点、目标和两端坐标、方向完全一致的查询在不同方法间只比对一次，能复用的旧内群 PAF 直接按坐标索引取出。

| 表中规则 | 含义 |
|---|---|
| declared | 只复核该方法列出的内群来源。桥接时包括中间参考上游的内群，不重复计票。 |
| all | 无论正向选取哪些模板，都复核该位点有坐标的所有内群。各方法共用同一组坐标。 |
| path | 同时通过前两项。使用中间参考时，再要求至少一个实际使用的中间种整对通过，其余中间种没有明确冲突。新结果与旧前向调用构型、方向、支架冲突或任一端偏移超过 8 bp 时否决。 |
| three | 在 path 的每份来源上进一步检查四个不重叠的 2 kb 区间。每个计入支持的来源至少三个区间通过，任何确定冲突都否决。 |
| four | 同上，但每个计入支持的来源需四个区间均通过。 |

每个 2 kb 区间各自统计比对列和精确匹配。沿目标正向追踪 EQX，负链查询先换算为遍历方向。以精确匹配位置外推断点，取中位数。至少 200 列且匹配率达到 60%，最佳片段 MAPQ 为 30–254，附近竞争片段达到最佳匹配碱基数的 85% 且指向不同支架、方向或投影相差超过 1 kb 时弃权。合格片段应位于预期侧，投影与原位置相差不超过 1 kb，区间顺序一致、互不重叠。另记录整侧最佳片段 4 kb 范围内匹配量不低于 85% 但单独判断会冲突的片段，在 three 和 four 中否决。两个相邻区间可以来自同一比对，计数只衡量覆盖范围和物理顺序。

## 基线

原 droAna2 的 16 处调用、elegans 的 2 处调用在 declared 口径重现 10 和 2 个双侧支持。复核全部内群后，S006257、S135177 和 S047265 分别多发现 1,410、1,877 和 26,593 bp 的邻域偏移。S143276 仅在扩大到全部内群后通过。故 all 的支持数为 9 和 1，path 为 8 和 1，four 为 3 和 1。额外冲突可能来自结构变异，不能简单认定为阳性错误。

## 新调用的实测结果

每格依次为 droAna2 和 elegans 通过核查的短插缺数。17 个长插缺均无前向读数。没有合并不同方法或不同物种的读数来计数位点。

| 方法 | 前向 | declared | all | path | three | four |
|---|---:|---:|---:|---:|---:|---:|
| alpha.11 | 16 / 2 | 10 / 2 | 9 / 1 | 8 / 1 | 3 / 1 | 3 / 1 |
| 直接定位加局部共线性 | 20 / 4 | 13 / 4 | 12 / 3 | 11 / 3 | 6 / 3 | 5 / 2 |
| 仅用桥接 | 3 / 2 | 2 / 2 | 2 / 2 | 2 / 2 | 2 / 2 | 1 / 2 |
| 联合方案 | 22 / 4 | 15 / 4 | 14 / 3 | 13 / 3 | 7 / 3 | 6 / 2 |

在 path 口径下，联合方案保留了 alpha.11 的全部 9 个双侧支持读数，新增 7 个，其中 3 个接合构型、4 个长构型。与直接定位加局部共线性相比，桥接独有的净增量为 **2 个长构型**。联合方案的 26 个初判中 8 个有回比冲突，2 个未决，因此 16 个通过。这些为不同靶物种的核查次数，不能据此计算真实召回率。

| 新读数 | 靶物种 | 构型 | path | three | four | 去掉桥接后仍通过 path |
|---|---|---|---|---|---|---|
| S013746 | ananassae | 长 | 是 | 是 | 是 | 是 |
| S044210 | ananassae | 长 | 是 | 未决 | 未决 | 否 |
| S144586 | ananassae | 长 | 冲突 | 冲突 | 冲突 | 否 |
| S293430 | ananassae | 接合 | 是 | 是 | 未决 | 是 |
| S298147 | ananassae | 接合 | 是 | 是 | 是 | 是 |
| S308112 | ananassae | 长 | 是 | 是 | 是 | 否 |
| S137853 | elegans | 长 | 是 | 是 | 未决 | 是 |
| S177271 | elegans | 接合 | 是 | 是 | 是 | 是 |

* S308112 的 erecta、sechellia、simulans 和中间参考 ficusphila 四个区间全部一致，yakuba 通过三个。S044210 的中间参考中仅 takahashii 整对回到预期位置，未达到三个区间。两者都不能由此认定为 TE。
* S144586 的右侧窗口在五个内群和三个中间种上都偏离预期，偏移为 −1,845 至 −1,668 bp。可能存在真实的邻域结构变异，本轮按预案否决。直接方案独有的 S285630 同样没有通过回比。
* 仅用桥接在 elegans 可以找到 S046443 和 S308112 两个有四窗口支持的长构型。联合方案检查直接来源时两处均出现竞争位置（COMPETITOR），故没有保留它们。没有把单一方法发现的候选追加入主表。
* 合计 31 个不同的目标位置，其中 22 个复用旧 PAF 的内群回比。所有方法的 73 条前向记录按 declared 和 all 两种口径重新分别运行旧版回比规则，结果均与本次整理相符。整段没有新发现的近邻竞争冲突。分成 2 kb 区间后，S309206 另有两处位置竞争被标为不确定。

## 重放

在同版源码根目录使用 Python 3.12。令 `old` 指向 alpha.11 验证包根目录，`v` 指向包含本次 `fly/bridges.tsv`、`real/{new,direct,bridge_only}/calls.tsv` 和 `return/real/` 的目录。离线模式复用已经整理好的 PAF。旧包只需 `baseline/short/calls.tsv`、`baseline/indels/calls.tsv`、`locate-distal/calls.tsv`、`reciprocal/{queries,loci}.tsv`。

```bash
set -eu
s=studies/validation/bridge
old=work/alpha11/TEvoX-validation
v=work/alpha12
out=work/returned
python3 -B "$s/return_test.py"
run_return() {
    python3 -B "$s/return.py" --baseline "$old" --bridges "$v/fly/bridges.tsv" \
        --calls "new=$v/real/new/calls.tsv" --calls "direct=$v/real/direct/calls.tsv" \
        --calls "bridge_only=$v/real/bridge_only/calls.tsv" "$@"
}
run_return --replay "$v/return/real" --output "$out"
for file in "$out"/*.tsv; do
    cmp "$file" "$v/return/real/$(basename "$file")"
done
```

重新比对还需原组装、其余外群的组装和旧包的 `reciprocal/*.paf`。沿用上面的函数，保证 minimap2 在 PATH 中，运行 `run_return --fly work/fly --refs work/polarity --output work/returned-fresh`。不同输出目录必须分开。

* queries.tsv 和 reuse.tsv 关联去重后的位点与旧索引。queries.tsv 的 sources 列汇总需要核查的全部来源，不代表每个方法实际使用了所有来源。
* loci.tsv 逐方法列出 sources、intermediates 与验证等级。anchors.tsv 记录原双侧判据。tracks.tsv、windows.tsv 和 competitors.tsv 记录每条物理轨迹的窗口、一致性和邻近竞争者。反向查询没有覆盖时仍保留记录。
* summary.tsv 的 S 和 G 分别代表短、长插缺。common、gained、lost 按相同靶物种、同一等级与 alpha.11 比较位点 ID。forward_discordant 独立记录同名位点的方向、状态、坐标或序列支架不一致数。各方法和各口径不可相加。
* 各方法的 `*.path.tsv` 等调用表保留原内群来源。向多外群树提供调用时，必须另行排除通向该读数的中间组重复计票。
