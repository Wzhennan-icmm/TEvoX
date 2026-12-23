# 共同参考坐标上的双侧定位模拟

这个基准检验两份组装通过第三份参考的两组链定位同一 TE 位点的能力。A、B 都是样本。每个 A 注释都有预先记录的 B 状态，推断程序只读取组装、注释和两组链。全部序列是合成 DNA。这里提供有明确来源的局部同源区块，检验范围限于给定链后的定位、配对、空位判定和证据不足时的处理。结果不能估计真实物种整基因组的建链准确率或物种树准确率。

## 开发和留出

使用 CPython 3.12.14 标准库冻结输入。以下命令从仓库根目录执行，每次使用新的输出目录。自测只用开发组。

```bash
python3 -B studies/validation/orthology/test_simulate.py
python3 -B studies/validation/orthology/simulate.py --split dev --output work/chain-dev
```

先固定算法、参数和判分规则，再使用留出组进行推断。冻结文件时已生成两组输入以核对摘要。种子是公开的，一旦根据留出组结果调参，后续验证需另建独立分区。

```bash
python3 -B studies/validation/orthology/simulate.py --split holdout --output work/chain-holdout
```

|分区|种子|每档每类重复数|A 成员|有注释伙伴|未注释完整伙伴|真空位|预期未知|
|---|---:|---:|---:|---:|---:|---:|---:|
|dev|731941|4|168|24|24|24|96|
|holdout|2948173|12|504|72|72|72|288|

每组包含 15%、25%、30% 三档 A 与 B 的碱基替换率，各有 14 类场景。每次重复同时产生一批相互关联的位点，不能把同一批内的各个拷贝当作独立实验。分区之间分别随机生成家族模板、侧翼、染色体片段和标识符。开发组和留出组共享生成规则。

`manifest.json` 记录生成器 SHA-256、分区、种子和输入哈希。对清单以外的十个文件逐个计算 SHA-256，将文件名到哈希值的字典用 `json.dumps(files, sort_keys=True).encode()` 序列化，再取 SHA-256。发布版另对两份链解压后按相同步骤计算内容摘要。任何内容变化均会中止，只有 gzip 编码不同时记录 original_encoding 为 false。以下为冻结时的生成器与原始分区摘要。

```text
9cf02162b48e9d61046952a665e79dba25e497b773c7c21677bacdedae62acb7  simulate.py
292b6ea5e50b732e261e1fd4081507961314f0eb72f3fab1b044716efab238fb  dev
8af929c55f5a85b24447d18d44387bedd5c6e083fef5a8f5b0176a9f6842d8b8  holdout
```

## 输入和对照

- `genomes.tsv` 引用 `A.fa`、`B.fa` 和各自的八列 BED。列序为 contig、起点、终点、成员 ID、分数、方向、家族、类别。每个样本的默认位点拷贝上限为 1。
- `chains.tsv` 包含 `genome_id`、`path` 两列，按相对路径指定 `commonToA.over.chain.gz` 和 `commonToB.over.chain.gz`。UCSC 链的 t 为正向共同参考，q 为样本，负向 q 的坐标在该序列的反向互补上计数。两条链由共同参考的 contig 和两侧同源碱基联系，链 ID 无配对含义。
- `common.fa` 只供核查链对应的参考碱基。`truth.tsv`、`manifest.json` 只供计分和溯源。真值由模拟事件直接记录，独立于链解析和推断。
- 三份 FASTA 和两份链的记录顺序分别打乱。每个 contig 的组装方向独立于 TE 自身方向，数据同时包含 A、B 相对共同参考的四种方向组合。

### 同源序列和稀疏链

每个同源片段先产生共同模板，再按替换率对片段长度取最近整数，抽取互不重叠的位置，约一半在 A 替换，其余在 B 替换。完整 TE 长度取 120、175、220、310、420、600、815 或 1200 bp，位点模板继承家族序列并先发生约 5% 替换。两端各保留 700 bp 的近端同源背景，其外由较短同源片段和独立生成的非等长间隔交替组成。每个场景在每档中恰有一半共同参考携带该 TE，此时 A 链和保留完整正交拷贝的 B 链还包含 TE 内部的局部同源块。共同参考为空时，该位置没有 TE 内部同源块。

每侧 700 bp 内只把三个片段写入链，距离断点最近的区块长 156 bp，靠断点端随机省略 0、2、5 或 8 bp。远端区块长 60 至 210 bp。链分数按每个对齐碱基 50 分计算，未模拟实际比对器的打分函数。开发组 A 的 2,388 个区块覆盖 40.42% 的样本碱基，B 的 2,301 个区块覆盖 35.21%。自测独立展开链区块，在共同参考断点左右核查距断点 9、20、100、155 bp 的样本坐标并检查底层序列、链端点、反向和缺口。

### 场景和判定

|场景|B 上的构造|预期状态|
|---|---|---|
|shared|完整同源 TE 且有独立注释|PRESENT_ANNOTATED|
|unannotated|完整同源 TE，删除其注释，须核查本体序列|PRESENT_UNANNOTATED|
|empty|无插入，左右同源侧翼直接相接|EMPTY_SITE_CONFIRMED|
|repeat_shared|三重复制背景中的有注释完整 TE|PRESENT_ANNOTATED|
|repeat_unannotated|三重复制背景中的未注释完整 TE|PRESENT_UNANNOTATED|
|repeat_empty|三重复制背景中的真空位|EMPTY_SITE_CONFIRMED|
|fragment|只保留 TE 前端或后端约五分之一至三分之一|UNKNOWN|
|replacement|以同长度无关序列替换 TE，不留注释|UNKNOWN|
|tandem|两个同族完整注释拷贝，中间隔 12 bp|UNKNOWN|
|family_shift|替换为同家族的另一份注释拷贝，插入断点偏移 85 至 180 bp|UNKNOWN|
|gap|原 TE 区间全为 N|UNKNOWN|
|one_sided|B 在第一侧断点处截断，缺少另一侧锚点|UNKNOWN|
|nonhomologous|能找到相似的同族注释体，两端均无同源背景，B 不提供相应链|UNKNOWN|
|ambiguous|B 有两条完全相同的候选序列，各有独立注释与同分链|UNKNOWN|

同一批三重复制的 A 拷贝在左右各 700 bp 和 TE 本体上完全相同，B 对应三份的侧翼也完全相同，但每份在不同染色体片段上，状态各异。远端区块与共同参考坐标可以区分这三份。相反，`ambiguous` 的两条候选链具有相同的参考区间和同源背景，证据不足以指向唯一伙伴。串联、偏移、残片和缺口均不宜作为完整单拷贝或确认空位。

## 计分

真值表延用 [远缘位点评分规则](../distant/challenge.md)。A、B 和共同参考的真值坐标都使用组装正向的 0 基半开区间。新增 `common_contig common_start common_end` 用于核对共同参考的真实插入或空断点。`strand` 表示 A 与 B 的局部相对方向。仅有真实且带注释的唯一伙伴时才给出 `b_id`。单侧、非同源和候选不唯一的情形将 B 坐标和方向置为点号。其余无法判定的情形给出结构变化的区间以便复核。

将推断生成的双物种状态表交给已有评分器。例如开发组输出为 `work/chain-dev/raw.states.tsv` 时可执行以下命令。

```bash
python3 -B studies/validation/distant/score.py \
  --truth work/chain-dev/truth.tsv --states work/chain-dev/raw.states.tsv \
  --output work/chain-dev/score.json
```

按每个 A 的直接成员独立计分。已注释阳性要求正确 B 成员 ID，未注释阳性要求正确 contig 且区间互惠重叠至少 70%，空位要求同一 contig 上的两个预测端点各自距真实断点至多 10 bp。缺失成员保留在真值分母。应未知场景上所有可声明的阳性或空位都计入误报，另报告错误拷贝、位置错误和弃权。
