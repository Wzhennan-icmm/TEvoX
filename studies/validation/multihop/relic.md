# 双物种古老 TE 残片复核

**双家族排除后未新增支持 yakuba–erecta 的独立 TE 插入。** 新版能识别被较长插缺隔开的两段同源序列。在上版没有合格共同参考的 70 处中找回 37 处线索，但这 37 处都未通过原宿主邻域检查，新的组装也未提供两物种一致的独立插入边界。没有用这些结果填补空位或增加树支持度。

[预案](relic-design.md) · [冻结哈希](relic-frozen.sha256) · [各组统计](relic-summary.tsv) · [分化分层](relic-strata.tsv) · [重点位点](relic-priority.tsv) · [扩展面板](relic-extra-review.tsv) · [新组装复核](relic-copy-leads.tsv) · [邻域](relic-context.tsv)

## 从局部命中到成对线索

`tevox-relic` 接受两个携带者分别对同一 TE 库的 BLASTN 局部比对。输入应为事先截取的候选区间及完整参考库。正反链均可。使用 5,126 条参考，沿用 [alpha.10](../ancient/detector.md) 的 116 条排除记录，涵盖 DNAREP1_DM、TART_DV、名称变体及对照强命中。排除项保留参加搜索。上游还需排查被屏蔽家族的历史注释和序列，库外或未注释别名仍可能漏过。

1. 每条局部比对两端跨度均须 ≥24 bp、得分 ≥27 bits，两条序列的重叠三核苷酸 Shannon 熵均 ≥4 bits。含 N 的局部比对按低复杂度处理。可单用一段，或在相同链上按参考顺序连接两段。两段间至少有一端间隔 ≥16 bp，两端间隔均 ≤512 bp，允许端点重叠最多 8 bp。
2. 每个物种独立要求覆盖查询的 40% 及至少 40 bp，并达到 47 分。单段直接使用 BLASTN 分数。两段的查询覆盖去重，分数相加后扣 18 分，再按重叠量每碱基扣 2 分。18 是按两个约 512 bp 间隔的搜索空间取的经验惩罚。联合分数未经显著性校准，不能解释为 E 值。
3. 两个物种必须在同一条参考上具有相同的段数，逐段交集均 ≥18 bp 且 ≥较长参考跨度的 60%。两种查询的间隔之差、在参考中对应间隔之差均不得超过 12 bp 或较大间隔的 20% 二者中的较大值。以两物种分数较低者排序。共同祖先留下的相同变化不能重复贡献两份独立信息。
4. 任一物种单独命中合格的被排除参考便否决整个候选，检查排除项时不要求复杂度。每个物种在单条参考上超过 64 个可用独立局部比对或 256 条合格路径时弃权。`EXCLUDED` 和 `REPETITIVE` 的备选区段仅供审计。其余有共同命中的记为 `REVIEW`，无充分证据的记为 `INSUFFICIENT`。每条参考每种模式只列最佳组合。

## 识别能力

冻结规则后比较 [alpha.10 的旧模拟](../ancient/detector.md) 和新增中断模拟。旧面板结果已知，新面板与规则一同设计，模拟预测及评分分开，均不构成独立实验室的盲测。下面每个数字表示真实来源记录在通过列表中出现的次数。单段与双段可重叠，两列共用排除判据。新版单段也改变了检索和打分，因此仅“联合减单段”的增量可归因于连接片段。

| 面板 | 例数 | alpha.10 | 新版单段 | 新版双段 | 新版联合 | 精确来源排第一 | 仅精确来源通过 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 旧退化模拟 | 192 | 145 | 160 | 0 | 160 | 105 | 19 |
| 新增中间插入 | 72 | 0 | 0 | 49 | 49 | 29 | 8 |
| 新增中间缺失 | 72 | 41 | 59 | 47 | 64 | 35 | 10 |
| 新增两组共计 | 144 | 41 | 59 | 96 | 113 | 64 | 18 |

* 旧面板精确来源恢复从 75.52% 提至 83.33%，新增 19、丢失 4。共同替换概率 35% 时从 19/48 提至 27/48。旧版有 2 对仅命中错误参考，新版有 0 对。536 对双核苷酸打乱对照与 48 对同参考不相交末端均未通过。
* 中断模拟精确来源恢复从 28.47% 提至 78.47%，新增 74、丢失 2。相对只用新版单段，连接片段多找回 54 个精确来源。新版 117 对有线索，其中 4 对仅命中错误参考，均为中间插入。旧版为 44 对中 3 对只命中错误参考。两侧分别取同库参考 65 或 80 bp，插入 85 或 115 bp 的共同背景，或在参考中跳过这么长的一段。共同替换概率 18%、24%、30%，两个后代各独立替换 3%，第二个后代反向互补。另造 144 对负例，依次改变第二段来源、颠倒顺序或使间隔相差 100 bp，各 48 对，两法均无通过。
* 共享同一参考不能说明基因组拷贝唯一。大量库记录近乎相同，得分相同按参考 ID 排序。命中精确来源的列表比首次命中准确得多，不能把 113/144 当成唯一分配的准确率。真实来源就在模拟库内。这些结果不能外推到未知家族或当成分支插入证据。

**并列命中的影响。** [排名审计](relic-rank.tsv)按不同参考 ID 统计，并保留每个 ID 的最强路径。旧模拟的 192 对中，精确来源排第一由 93 提高至 105。新版过筛的 160 对中，93 对有并列最高分，另 67 对只有一条最高分，其中 65 对识别正确。中断模拟的 117 对线索中，75 对并列，另 42 对只有一条最高分，其中 34 对正确。单一最高分仍可能指向错误参考。70 个追加实测位点的 37 个线索中，14 个有并列最高分。这项事后统计不改变上面的通过判据。

## 实际位点

**P09 和 P10** 仍无两个物种共同的合格片段。P09 在 yakuba、erecta 分别有 6、30 条达到单段最低复杂度、长度和 27 分的局部命中，其参考集合交集为 0。两侧最高分分别为 39.4 和 37.9，后者命中 TcMar-Tc1，三核苷酸熵 3.89，低于门槛。P10 分别为 4、1 条合格局部命中，最强 31.6 和 30.0，参考集合交集同为 0。即便使用两个相距很远的小片段，也不能在当前证据中得到共同参考。

134 对原组装记录中，P03 和 C22 得到线索，250 对新投影中仅 C22 的两次投影复现。上版命中的 C103 在共同参考比对中含 N，未通过新版复杂度要求。P03 的同源片段跨候选边界，C22 大部分与宿主编码区重合，详见[原注释复核](../ancient/detector.md)。本次没有复核出新的独立家族。

查看上述结果后追加一组探索性复核。沿用 [alpha.12](../bridge/te.md) 的目标物种预选，保留全部 70 个原来没有共同合格参考且通过两家族排查的位点。37 个有线索，其中 9 个双注释、28 个单注释。31 个同时支持多条参考。另有 15 个被排除项否决。原来 6 个两侧宿主邻域相符的位点均无合格线索。37 个新线索在原组装中都没有通过同一条宿主比对跨越两翼的要求。

* 仅有 TEL006701 和 TEL190628 需要连接两段才能过筛。前者双注释 TIRANT_I，最强参考为 LTR/Gypsy，双物种对应两段都落在参考的前 1,103 bp。后者单注释 Gypsy2_I，两条来源的最佳参考区间第二段同为 [4726,5359)。二者均未通过原始正交定位。
* 用 [tevox-copy](copy_design.md) 对全部 37 个候选重新检查四个组装，包括无双注释者，独立检查远侧宿主锚点。坐标从 0 起算，右端不含。进一步以 [Gebert 注释](copy_host_design.md) 复查两个 GCA 组装上的全部 25 个正向投影。要求投影主体至少 80% 有注释，左右 1,200 bp 各至多 20% 被注释覆盖，且能映射到已知染色体。没有一个投影同时满足。注释存在遗漏或边界差异，这项检查不能证明生物学上的缺失。
* TEL006701 在 GCA_047112585 回投通过，但 CM105143.1 上的 [1319995,1321464) 完全落入 7,632 bp 的 LTR/Gypsy 注释 [1319542,1327174)，两侧各 1,200 bp 均被重复覆盖。在 GCA_047116545 两侧近端均无可用匹配。TEL190628 在这两个 GCA 组装均失败。只有 TEL125447 在两份 GCA 组装上都双向返回，但 yakuba 的投影两侧完全被重复覆盖，erecta 的投影主体无重复注释。

## 追查 TEL125447 的同源片段与宿主关系

[同物种回投](relic-copy-overview.tsv) · [局部比对](relic-local.tsv) · [完整 Copia](relic-copia.tsv) · [符合同源范围的局部片段](relic-core.tsv) · [长邻域跨物种回比](relic-target.tsv)

37 个新线索在两个 yakuba 组装中各有 6 个通过同物种双向检查，两个 erecta 组装中分别有 7 个、6 个。唯一在四个组装都通过的是 TEL125447，旧注释为 Copia2_I。两个物种的原查询在同一条 LTR/Copia 参考记录上最佳区间均为 [1505,1856)。这种家族内的同源性值得复核，但不足以给插入事件定位。

* 对两份 GCA 上的投影各加两侧 5,400 bp 做 BLASTN 局部比对。最长跨主体的匹配有 1,081 列，89.917% 一致，位于左近端 500 bp、主体、右近端 500 bp 对应区域的精确匹配分别有 311、380、231 个。这是使用同一区间边界的事后描述。`local.tsv` 的起止沿用 BLASTN 在正链窗口上的 1 起算闭区间，其他派生表中的基因组坐标均为 0 起算半开。
* 以 Gebert 的 yakuba 注释合并考察 CM105142.1 上的 [23726001,23730222)，包含左右各 195 bp 的 N_170 及中间 3,831 bp 的 N_288，三段均标作 LTR/Copia。以该 4,221 bp 区间及其两侧序列为查询，在 erecta 的投影中点左右各 15 kb 上搜索。左右两条末端注释分别只有一个命中，而且同落在 CM120427.1 的 [23614508,23614690)。中间段的一条命中正好到达这个切点，但两个 1,200 bp 的外侧宿主查询均无合格比对。两项 BLASTN 均沿用本工具的打分参数及 E ≤0.01，E 值只适用于该局部搜索空间。
* 对两个 GCA 都有正向投影的 4 对线索，把各自投影左右各加 30 kb，用 minimap2 2.30 在对方全基因组重新定位，取 MAPQ 30–254 的主比对，复查 [alpha.12 近远宿主窗口](../bridge/te_anchor_design.md)。两种方向共 8 次均无覆盖预期位置两侧的合格整段。TEL125447 的 yakuba 中央片段指向原 erecta 邻域，但从 erecta 反查，覆盖中央片段的主比对指向同一条 yakuba 染色体上另一个 Copia 区间 [29873953,29878061)，方向为负、MAPQ 60，距预期位置约 6.15 Mb。这是比对区间而非新推断出的插入边界。即便同一物种多个组装都能复核其拷贝，仍无法把这两个物种中的拷贝配为唯一正交插入。

* 在另外完成的 [GCA 整组装比对](relic-whole.tsv) 上按相同宿主标准检查这 4 对。全部缺少一条能覆盖两侧 1,200 bp 预期位置的合格主比对，包括 TEL125447。归档的序列比对子集为空，保留了原始压缩全基因组 PAF 的 SHA256。局部和全组装方法共用两个物种的基因组，不能当成独立样本。

## 使用和重放

输入表头严格为 `locus_id left_id right_id`，以制表符分隔。后两列为两个原始携带者的唯一查询名。排除文件每行一个参考 ID。BLASTN 使用下列参数，本批为 BLAST+ 2.16.0。保持名称不截断，搜索整个库，尤其不能在比对前移除排除项。

```bash
blastn -task blastn -query pairs.fa -db library/db -word_size 7 -dust yes \
  -reward 1 -penalty -1 -gapopen 3 -gapextend 2 -evalue 10 -max_target_seqs 10000 \
  -outfmt '6 qseqid sseqid qlen qstart qend sstart send bitscore evalue pident length qseq sseq' > hits.tsv
tevox-relic --pairs pairs.tsv --blast hits.tsv --exclude-refs excluded.txt --output leads
```

`pairs.tsv` 报告每对最终状态、通过参考记录数和最佳参考。每种模式每条参考的最佳分段及原始坐标保存在 `leads.tsv`，按参考正向排列，反链查询坐标随之递减。仅取 `REVIEW` 行复核。`hsps.tsv` 保存打分所需的坐标、得分及复杂度，可用 `--hsps` 代替 `--blast` 离线重判。不同比对评分体系的输出不能直接套用。

从同版源码根目录和并列的验证包重放。需要 Python 3.8+，所有输出为新目录。离线重放读取已保存的 HSP、旧版评分、正反向 PAF、间隙区间、主体相似度表、局部比对记录和注释子集。不重新运行 BLASTN 或提取序列。

```bash
s=studies/validation/multihop
v=../TEvoX-validation/relic
sha256sum -c "$s/relic-frozen.sha256"
python3 -B tests/test_tevox_relic.py
bash "$s/relic_replay.sh" "$v" work-relic
```

从原始数据再生成时，参照 [alpha.9 库](../references/library.md)、[alpha.10 模拟](../ancient/detector.md)和 [alpha.12 候选](../bridge/te.md)准备输入。使用 CPython 3.12.14、BLAST+ 2.16.0 和 minimap2 2.30。生成的测试数据使用固定种子 142985。从原始 alpha.10 脚本生成 `work/detector`，无需复跑其中的无种子扩展。新旧 `tevox-ancient` 的判据相同。

```bash
make ancient-scan
s=studies/validation/multihop
d=work/relic
a=work/detector
b=work/library/results
t=work/te12
mkdir -p "$d"
python3 -B "$s/relic_generate.py" --library "$b/library.fa" --excluded "$a/excluded.txt" \
  --scanner build/tevox-ancient-scan --output "$d/split"
python3 -B "$s/relic_extra.py" --fly work/fly --loci "$t/family/loci.tsv" \
  --anchor "$t/anchor.tsv" --output "$d/extra"
bash "$s/relic_map.sh" "$a" "$b" "$d/extra" "$d/split" "$d/mapped"
cmp "$v/hashes.txt" "$d/mapped/hashes.txt"
bash "$s/relic_assemblies.sh" "$d/mapped/extra/pairs.tsv" "$t/family/loci.tsv" \
  work/fly work/genomes "$d/copy"
python3 -B "$s/relic_context.py" "$d/copy" "$d/mapped" --source work/renew
python3 -B "$s/relic_target.py" "$d/copy" "$d/mapped/target.tsv" --genomes work/genomes --source work/renew
python3 -B "$s/relic_wga.py" "$d/copy" "$d/mapped/whole.tsv" --paf work/renew/ye.paf.gz
python3 -B "$s/relic_local.py" "$v" work/genomes "$d/mapped/local.tsv"
python3 -B "$s/relic_copia.py" work/genomes "$d/mapped/copia.tsv"
cmp "$v/copia.tsv" "$d/mapped/copia.tsv"
cmp "$v/local.tsv" "$d/mapped/local.tsv"
```

`hashes.txt` 每行记录面板名、查询 FASTA 和原始 BLASTN 表的 SHA256。验证包不含原始序列。旧表和新增真值随包提供。`summary.tsv` 中阳性统计真实来源在列表中，阴性与实测统计任一线索，实测没有可计算的错误真值。独立分支仍需可信正交关系、家族归属、外群空位与重复拷贝排查。
