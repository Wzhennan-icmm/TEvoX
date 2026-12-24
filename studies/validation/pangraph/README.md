# TEvoX alpha.21 · 果蝇图定位及非自主元件筛查

[中文结果](../../../docs/PANGRAPH.zh-CN.md) 汇总了局部图、实际接头、模拟干预、基因组筛查和同位点回查。两个新命令都是可选工具，默认树和历史证据表的写入规则保持原样。

## 离线复算

解压本版验证包，在源码根目录执行。使用 Python 3.9+ 标准库、Bash、gzip、sha256sum 和 cmp。指定全新的输出目录。可选的单文件交互报告还需 Pandoc。

```bash
s=studies/validation/pangraph
bash "$s/replay.sh" ../TEvoX-validation check21
python3 -B "$s/report.py" ../TEvoX-validation report21.html
```

复算检查验证包摘要，重算图的判定、同源路径、重复区块、宿主冲突、模拟结构家族、全基因组候选分组及同位点回查。输入含测量特征、坐标与对齐操作。重做碱基搜索或输出带真实碱基的 GFA，需要另备原始数据。历史 ledger.tsv 中 G 系列按全名连接，W 系列不进入本轮两携带者面板。U 和 R 系列单独计数。focus.tsv 是指定候选与对照的结果，panels.tsv 按系列和两种方法分别统计。相同数字不同前缀的记录不合并。

## 两个独立入口

- [局部图说明](graph.md) 给出窗口和回映表格式、方向、支持门槛、GFA 与模拟数据。见 [MARINA 实测说明](marina.md) 了解组装复查、切点网络和代理选取。
- [拷贝和宿主筛查](copies.md) 给出真实拷贝收集、宿主注释、排除库和区块归并方法。[初始设计](family_design.md) 与 [追加末端共识](family_pool_design.md) 分别规定两种复核标准。

```bash
tevox-graph --windows windows.tsv --anchors anchors.tsv --output graph-new
tevox-nonauto --panel panel.tsv.gz --output repeats-new
tevox-nonauto --replay repeats-new --output repeats-check
```

非自主筛查使用制表符分隔的表头，字段顺序如下。每个 locus_id 必须有两个 carrier，零或多个 copy。sample 在该假设内唯一，assembly 和 contig 指真实组装，start 和 end 在组装正链上从零开始，右端不包含。strand 为 + 或 -。按同源方向准备 left、body、right，负链先反向互补并交换侧翼。两翼各至少 120 bp。body 长度要等于 end 减 start。碱基仅限 ACGTN。block 为预先确认的来源区块，相同 block 合并，请为未关联记录使用不同标识。label 无命中时填点号，边界不确定的重叠填 PARTIAL。host、veto 和 saturated 必须是 0 或 1，分别表示宿主竞争、家族排除、未穷尽搜索或多解。使用自备面板时，需在上游检查别名和宿主并传入标记。未知覆盖不能解释为真实阴性。

```text
locus_id sample assembly contig start end strand role left body right block label host veto saturated
```

还会合并同一 contig 上距离不超过 50 kb 的区间，以及两侧各共享非简单 15-mer 的记录。载体所在区块不参与投票。每区块以对载体本体的最高相似度选一条代表，排除宿主、长元件背景、低复杂度及标记的竞争者。等长序列逐列比较，异长使用 SequenceMatcher 的匹配区块比例，属于相似度近似。summary.tsv 为原始规则，pooled.tsv 为单独的末端共识复核，families.tsv 在后一种规则下合并物理重叠的提名。校正概率只描述给定拷贝选择、局部背景和独立区块假设下的重复信号。尾部命中、已命名参考、候选家族均需单独复核。该程序不凭短序列或缺乏长开放阅读框认定非自主性。

## 从原始果蝇数据重做

按 copies/sources.tsv 和上列分项说明准备既有数据目录 b，包含 alpha.20 的净化库和排除表。本段固定使用历史目录名，选择未含 a21 的工作副本。需要 C++17、minimap2 2.30 和 BLAST+ 2.16。两套 GCF 组装各使用一个 .fa 及相应 .gff.gz。全基因组结构搜索先于参考库筛查，分组要求等长、相同倒置端、至少一个相同内部种子和全长至少 70% 相同。长短不一致或末端严重侵蚀的家族可能漏检。不同染色体或间隔超过 50 kb 才算分散，侧翼共享两个非简单 15-mer 的位置不得共同入选，单词出现于超过 128 个位置时屏蔽对应记录。

```bash
s=studies/validation/pangraph
b=../scratch
a=$b/a21
bash "$s/seed_live.sh" "$b" "$a/seeds"
python3 -B "$s/seed_group.py" "$b/a9/genomes" "$a/seeds/bundle"
python3 -B "$s/seed_library.py" "$b/a20/clean" "$a/seeds"
PYTHONHASHSEED=0 python3 -B "$s/seed_score.py" local "$a/seeds/bundle"
bash "$s/copies_live.sh" "$b" "$a/copies" "$a/seeds/contexts.fa"
python3 -B scripts/tevox_nonauto.py --panel "$a/copies/panel.tsv.gz" --output "$a/nonauto/full"
python3 -B "$s/seed_score.py" score "$a/seeds/bundle" "$a/copies/bundle/seed_hosts.tsv.gz" "$a/seeds/bundle"
python3 -B "$s/nested.py" live "$b/a20/clean" "$a/seeds"
bash "$s/marina_live.sh" "$b" "$a/marina"
```

nested.py 是对筛查后发现的同一 Pao 参考及其端点的专门复核，不能推广为任意家族的显著性检验。按 [15 个成员回查](testsites_design.md) 重建跨组装对应关系。全基因组筛查中的中心数、不同边界假设和同源组数分别保留，避免把同一插入重复计票。

## 结构组的后续检查

按 [Pao 两翼](outer.md) 与 [候选空接头](cross.md) 说明完成测量，在新的 a21/cross/bundle 目录生成投影。然后运行以下命令。回贴敏感性分析见 [回贴设计](return_design.md)。core 的 BLAST 坐标沿用 1 起始闭区间。其余返回坐标为 0 起始切点。边界修订后的核心额外排查外显子和转录本，重叠记录继续显示供审计。

```bash
mkdir -p "$a/cross/bundle"
python3 -B "$s/cross_live.py" "$b" "$a/cross/bundle"
python3 -B "$s/core_check.py" live "$b" "$a/core"
python3 -B "$s/return_check.py" "$b" "$a/returns"
python3 -B "$s/return_check.py" "$b" "$a/returns/sensitive" sensitive
python3 -B "$s/arm_extend.py" "$b" "$a" "$a/returns/sensitive"
for mode in '' /sensitive; do
    python3 -B "$s/return_score.py" "$a" "$a/returns$mode" "$a/returns$mode"
done
python3 -B "$s/return_pair.py" "$a" "$a/returns" "$a/returns"
```
