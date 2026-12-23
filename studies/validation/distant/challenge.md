# 远缘物种间 TE 位点重建和空位判定的冻结模拟

本实验考察原始序列分化、重复背景、结构变化及注释漏检对 TE 位点定位和状态推断的影响。先生成两个物种的合成序列、注释及来源真值，再由待测流程独立比对和推断。合成数据不代表果蝇真实序列或真实分化时间，也不能评估系统发生树的正确率。

## 复现与留出边界

从仓库根目录执行，生成器仅使用 Python 标准库。冻结时使用 CPython 3.12.14。每次指定一个新目录。先在开发组开发和调试，固定流程、可执行文件和判分规则后再评估盲测组。

```bash
python3 -B studies/validation/distant/challenge.py --split dev --output work/distant-dev
python3 -B studies/validation/distant/challenge.py --split blind --output work/distant-blind
```

| 分区 | 种子 | 每档每类 | A 源位点 | 真空位 | 有注释的真配对 | 目标未注释但完整 | 证据不足 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| dev | 483703 | 8 | 240 | 48 | 48 | 24 | 120 |
| blind | 961387 | 24 | 720 | 144 | 144 | 72 | 360 |

两个分区分别生成家族序列、染色体序列、方向、位点位置和随机成员 ID。分区内多条记录共用家族、染色体或重复背景，不能视为独立演化实验。两组生成规则相同。种子公开，盲测依赖先冻结再评估的顺序。若看过盲测结果后继续修改推断，应另设独立批次。

`manifest.json` 保存代码哈希、种子、规模和六份文件的 SHA-256。按文件名排序，将文件名到哈希的字典用 Python 的 `json.dumps(hashes, sort_keys=True).encode()` 序列化后计算分区 SHA-256。生成器核对以下预先锁定的分区摘要，任何不同都报错。分区哈希不包括清单自身。

```text
71b596c23666e6fc2931f28a4c9851f40203479dadd0ef859b6d1d235870ab68  challenge.py
d28135c3344afebc78f0d07da397ddd96916b06350cf2fcca7fa0883adb5d35c  dev
4d68bd87480df300d6adbf025143d292eef5e248a03ccca0cbdb6899f7d9fa2b  blind
```

## 数据设计

- A 为查询组装，B 为目标组装。每档替换率为 15%、25% 或 30%，在同源片段内对指定数量的不同位置各替换一次。每段侧翼的每个完整 400 bp 窗口内，随机选 64 bp 短段仅替换 4 个碱基，余下替换分摊到保守段以外。模拟的是局部保守性差异。目标替换率对每个整段按最近整数计数，不能套用到任意短窗口或非同源片段。
- A 的 TE 取自 8 个随机家族，长度 120 至 630 bp，拷贝相对家族模板有 5% 替换。两物种共享的 TE 本体按对应分化档均匀替换。两侧各有 3,000 至 4,300 bp 随机背景。没有预填比对路径、两物种染色体对应表或引导树。
- 每份同源片段含 8 个打乱顺序的内部位点和 1 个末端位点。每对片段中一个 B 序列保持方向，另一个反向互补。重复对照在两条 A 序列之间复制相同 TE 本体和左右各 640 bp 的近端序列，B 的两份近端侧翼也相同，但一份保留 TE，另一份为空。只有远端背景能够区分两份近端重复的来源。另设非同源诱饵序列。各组装的 FASTA 记录独立打乱，BED 按坐标排序。

| case | B 的构造 | expected |
| --- | --- | --- |
| shared | 完整 TE 并有正确注释 | PRESENT_ANNOTATED |
| empty | 移除整个 TE，直接拼接左右同源侧翼 | EMPTY_SITE_CONFIRMED |
| unannotated | 完整 TE，无注释 | PRESENT_UNANNOTATED |
| fragment | 只保留约五分之一至三分之一的前端或后端片段 | UNKNOWN |
| replacement | 以长度约为原 TE 的 80% 至 120% 的独立随机序列替换 | UNKNOWN |
| gap | TE 及两侧各 40 bp 均为 N | UNKNOWN |
| repeat_shared | 重复对照中有注释的完整拷贝 | PRESENT_ANNOTATED |
| repeat_empty | 重复对照中直接拼接两侧同源侧翼的拷贝 | EMPTY_SITE_CONFIRMED |
| one_sided | B 在插入点截断，无法核查另一侧 | UNKNOWN |
| decoy | B 有与 A 的 TE 仅相差 3% 的同家族注释，但两边背景均为独立随机序列 | UNKNOWN |

## 文件和判分口径

`genomes.tsv` 引用 `A.fa`、`A.bed`、`B.fa`、`B.bed`，每个物种的每位点回退上限为 1。两种重复背景在各自的独立位点上有自己的来源，不应只因近端相同合并成一个位点。开发组 A、B 的序列长度分别为 1,905,435 和 1,783,705 bp。盲测组分别为 5,679,774 和 5,323,199 bp。

`truth.tsv` 与 `manifest.json` 仅用于核查与计分。按 `a_id` 对应 A 的输入成员，禁止按推断产生的 TEL 编号对齐。每个 A 注释成员恰有一行。所有坐标均为所在组装正向的 0 基半开区间。列含义如下。

- `a_id`、`b_id` 为源注释 ID 和真实有注释的目标伙伴 ID。只有 `shared` 与 `repeat_shared` 填写 `b_id`。诱饵的 B 注释不是真实伙伴，任何指向它的配对均属误配。
- `divergence` 为整数百分比，`case`、`expected` 见上表，`family` 为 A 的注释家族。
- `a_contig a_start a_end` 是 A 的完整 TE 区间。`b_contig b_start b_end` 是 B 上的真值区间或空位点。真空位严格满足 `b_start == b_end`，位置两侧有完整同源背景，且插入点无 N 或其他插入。片段、替换和缺口填写各自实际占据的区间。单侧截断和非同源诱饵在 B 无双侧可定位区间，三个字段均为点号。
- `strand` 给出 A 相对于 B 的区域方向，和 BED 中 TE 自身方向不同。单侧截断和诱饵为点号。

建议同时报告真实目标配对的精确率与召回率、明确状态的覆盖率、真空位召回率和错误空位声明数。定位正确需要检查 B 区间或空位点，重复对照尤其要核查目标 contig。保留所有源位点作为分母，未比对成功也应计作未恢复。`UNKNOWN` 代表证据不足，应单列错误肯定声明，不能把截断或非同源诱饵解释为已知的生物学缺失。零分母的指标记为无法估计。此生成器只产生输入和真值，不包含具体判分器。

## 独立计分

在生成 TEvoX 的两物种联合状态表之后，从仓库根目录执行。支持未压缩状态表和 `.tsv.gz`，输出须使用新路径。测试仅使用手工小例子。

```bash
python3 -B studies/validation/distant/test_score.py
python3 -B studies/validation/distant/score.py \
  --truth work/distant-dev/truth.tsv --states work/distant-dev/raw.states.tsv \
  --output work/distant-dev/raw.score.json
```

每个 A 的直接注释成员都参与计分。只在同一份状态表内按 `locus_id` 关联该成员与 B 的行。仅有 B 成员或 A 只有投影的位点不会产生虚构的 A 真值。漏掉的 A 成员和缺少 B 行的位点仍留在真值分母。输入不允许同一物种在同一位点有两行，或同一个 A 成员出现两次。

- `annotated` 对有注释的真实伙伴按 B 成员 ID 计分。每条 A 与 B 的成员链接独立计数，包含真实链接及额外错误链接的位点会同时贡献 TP 和 FP。
- `unannotated` 要求 B 预测为未注释阳性、contig 正确，且重叠长度占真实区间和预测区间各自的比例均至少为 0.70。
- `empty` 要求 B 预测为确认空位、contig 正确，且报告区间的两个端点距真断点均不超过 10 bp。预测的中点接近真值仍可能不合格。
- `claimable=false` 和非二元状态均视为弃权。声明状态错误或位置不合格时，所报类别增加一个 FP，若真值可判且没有匹配则真值类别增加一个 FN。每个可判源位点最多贡献一个 TP。`all` 为三类 TP、FP 和 FN 的微汇总。`n` 是全部源位点数，`abstentions` 含缺行。
- `traps` 按预期为 UNKNOWN 的源位点统计不应出现的二元声明，含三类分项及总误报率。一个陷阱有多个错误注释伙伴时，`traps.fp` 只计一次，`annotated.fp` 逐条计数。
- `wrong_links` 逐条统计所有错配的注释链接。`wrong_copy` 按源位点标记目标应可判且投影到其他 contig、未命中预期的目标注释 ID 或真实注释链接外另有误配的情况。`wrong_position` 统计投影状态和 contig 都正确但区间或断点不合格的位点。`errors` 可追溯到每个失败成员。上述诊断与三类 FP 有重叠，不能相加。

报告包含 `overall`、`by_case`、`by_divergence` 和 `by_divergence_case`，最后一项先按分化档再按场景索引。各项均报告真值数量、声明数量、TP、FP、FN、精确率及召回率。分母为零时返回 JSON 的 null。
