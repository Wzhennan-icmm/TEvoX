# TEvoX 0.5.0-alpha.3 实测与用法

基于 [alpha.2 的开发提交 a176413](https://github.com/Wzhennan-icmm/TEvoX/commit/a1764135985e191d2dbc94ccba262d2ce5112a83)。本版默认启用 `v2`，保留 `--inference legacy`。DNA 共线性需要单独开启。

**结论**　预先冻结的多拷贝困难模拟中，按两条使用路径等权计算，位点重建误差相对减少 **80.75%**，通过 20% 的预设门槛。主要改善是减少误拆。无 MCScanX 的数据需要额外的独立 DNA 比对和可信的染色体归属才能得到此项收益。两版在选定的人和小鼠窗口上表现相同。真实多倍体中的拷贝归属准确率仍缺少独立验证。

## 如何使用

运行 `make -j4` 编译，运行 `make check` 验证。下例使用 [README 中的输入格式](../README.md#multi-genome-alignment-and-mcscanx-context)。将结果写入不同前缀，便于比较。

```bash
mkdir -p results

# 已有 MCScanX 时保留原来的基因锚点
./tevox graph --manifest genomes.tsv --alignments alignments.tsv \
  --synteny synteny.sources.tsv --output results/mcscanx

# 没有 MCScanX 且能确认染色体归属时
./tevox graph --manifest genomes.tsv --alignments alignments.tsv \
  --dna-synteny --chromosome-map chromosomes.tsv --output results/dna

# 复现旧版的无先验结果。对照 MCScanX 时也要给旧版传入同一个 --synteny 文件
./tevox graph --manifest genomes.tsv --alignments alignments.tsv \
  --inference legacy --output results/legacy
```

`chromosomes.tsv` 按制表符分隔。下例的 B 有两个不同染色体，属于同一染色体的片段应使用相同的染色体编号。

```text
genome_id	contig	chromosome_id
A	chr1	1
B	seq1	1
B	seq2	2
B	unplaced_3	.
```

- `pair` 和 `graph` 均支持 `--inference v2` 与 `--dna-synteny`。DNA 模式与 `--synteny` 互斥。给定 `--chromosome-map` 时须同时启用 DNA 模式。
- 染色体归属不明可省略该行或写 `.`。缺少映射时不增加拷贝名额。不同 contig 名称可能来自同一条染色体，将它们直接当作不同染色体会增加误并风险。
- DNA 模式使用原生 PAF。保留 `cg:Z` 以及 `--eqx` 或 `--cs=long` 生成的局部一致性证据。单条长比对、同一比对的反向视图或单侧信号不能充当两个独立锚点。仅有 MUMmer delta 时不能据此增加 DNA 拷贝名额。

## 改动与核查方法

1. **候选与分组。** 输出排序沿用局部打分。建图按可行性、成员归属分数及稳定的局部次序筛选。具有强拷贝证据的近优比对可以参与图优化。保留竞争匹配，联合求解匹配与分组。默认不超过 18 条有效边的连通分量精确求解，更大分量用确定性多起点启发式。精确性仅覆盖过滤后保留的图。
2. **MCScanX。** 对跨越同一对基因锚点的 TE，要求双方各有唯一通过检查的上下文、共用唯一匹配块、内外锚点次序与方向一致，并具有高质量序列证据。该例外只对满足条件的配对生效。
3. **DNA 拷贝。** 中央比对的左右两侧各需独立、同向且次序一致的邻近比对，在两个序列上都与中央记录分离。两侧距离各不超过 50 kb，较大间隔不超过较小间隔的两倍加 1 kb。邻近比对至少匹配 100 bp，一致性至少 90%，MAPQ 至少 20 并满足用户阈值。等距冲突、缺侧或方向冲突时不增额。中央候选须可判、同家族、接近最优，TE 对齐比例至少 80%，局部综合一致性至少 90%，本体一致性至少 50%。同一中心 TE 在另一基因组有至少两个无歧义且分属不同已知染色体的伙伴时，允许各占一位。其他情形保留 `max_locus_copies` 约束。DNA 证据不推断 WGD 事件。
4. **空位点。** 继续要求局部序列支持。两侧翼各自一致性至少 50%，单段连续查询端插入覆盖源 TE 至少 70%，目标残留含边界删除最多 30%。未注释存在也要有至少 50% 的本体一致性。证据不足时保留未知状态。共线性本身不能确认空位点。
5. **审计。** `run.json` 的 `config.inference` 与 `config.dna_synteny` 记录模式。新版写入 1.3.0，旧版写入 1.2.0。`candidates.tsv` 可查 `graph_retention_reason`，`edges.tsv` 可查 `copy_evidence` 和左右证据组。核对 `selected` 才能知道边是否入选。详见[证据格式](SCHEMA.md)。成员分数保持 `UNCALIBRATED`，不能解释成正确概率。

## 冻结困难集

4 批开发模拟与 20 批留出模拟分开。每批含 2、4、6 拷贝三组，共 60 组留出情形。每组都跑五种配置，包含方向变化、缺失拷贝、重叠、串联、跨锚、家族冲突和低质量比对。生成器预先产生祖先真值，推断程序不接收真值。公开的生成机制在两个分区相同，盲测范围限于留出的模拟批次。

| 比较路径 | 旧版 B³ F1 | 新版 B³ F1 | 旧版成对精确率 | 新版成对精确率 |
| --- | ---: | ---: | ---: | ---: |
| 两版都使用 MCScanX | 0.95857 | 0.97694 | 0.97873 | 0.97949 |
| 旧版无先验，新版加 DNA 锚点和染色体表 | 0.57930 | 0.93408 | 0.97587 | 0.99370 |
| 上述两条路径等权，主验收指标 | **0.76893** | **0.95551** | **0.97730** | **0.98660** |
| 两版均无共线性，单独对照 | 0.57930 | 0.57930 | 0.97587 | 0.97587 |

相对误差减少量为 `(F1新版 − F1旧版) / (1 − F1旧版)`。按整批配对自助抽样 2,000 次，主指标 95% 区间为 **79.04% 至 82.29%**。单独使用 MCScanX 时相对减少 44.34%，新增 DNA 证据后相对减少 84.33%。后者比较了提供不同信息的两种流程。区间只描述模拟批次差异。

| 设定拷贝数 | 旧版与新版均无先验 | 新版 DNA | 旧版 MCScanX | 新版 MCScanX |
| --- | ---: | ---: | ---: | ---: |
| 2 | 0.78855 | 0.93270 | 0.96987 | 0.98166 |
| 4 | 0.54121 | 0.93801 | 0.95946 | 0.97896 |
| 6 | 0.40813 | 0.93154 | 0.94638 | 0.97019 |

主比较成对召回率从 0.53691 升至 0.88443。平均每次运行误拆从 91.025 对降至 19.275 对。**误并从 2.417 对升至 2.700 对**，B³ 精确率从 0.99065 略降至 0.99056。成对精确率上升与误并数增加可以同时发生，因为恢复的正确配对更多。对误并敏感的分析应复核新增的拷贝边。

两版真值成员覆盖率均为 100%。每组另有 4 个可判的单拷贝状态对照，含 1 个已知空位点。两版各配置均正确识别 60/60 个空位点，已知非空对照中误报为 0，可判对照准确率及覆盖率均为 100%。另 4 个低证据对照中，平均每组作出声明的次数从 2 降为 0。此项不衡量多拷贝中的逐拷贝空位准确率。

原仓库的 36 组回归比较均无退步。有 MCScanX 的 18 组 B³ F1 从 0.99673 至 0.99826 升到 1.0。另 18 组没有独立拷贝证据，两版相同，最低仍是 0.31034。单独的拥挤压力案例中，两端各有 65 个近邻干扰项，图候选上限为 64，唯一真配对从漏检变为保留。此例未计入主指标。

## 公开数据复核

| 数据与范围 | 旧版 | 新版 | 可得结论 |
| --- | ---: | ---: | --- |
| GIAB HG002 已知空位点，历史 asm10 参数 | 41/42 | 41/42 | 同一位点侧翼不足，仅评估阳性召回 |
| 小鼠 CAST PCR，历史 asm10 参数 | 10/10 | 10/10 | 8 个空位和 2 个存在均正确 |
| GIAB 与小鼠，asm5 及窗口参数 40 | 41/42，8/10 | 41/42，8/10 | 两个小鼠位点缺少跨越比对，均保留在分母 |
| 拟南芥 Nyl-7 与 Sq-1 五条核染色体 | 634 个确认空位 | 631 个确认空位 | 缺少真值，只比较判定变化 |

在原始目标组装全范围重新比对 52 个源 TE 及其两侧各 50 kb，并读取真实目标注释。源端只标注选定区间，家族及链未知。六份下载和 52 条参考等位序列均经核验。人和小鼠本轮采用选定窗口，两组比对设置下各自的新旧版判定一致。未复跑这两对的完整全基因组流程，也未将选定窗口外推为全基因组准确率。[复现说明](../studies/validation/window_replay.md)和[历史参数报告](../studies/validation/accuracy_v2/windows_asm10.json)及[敏感性报告](../studies/validation/accuracy_v2/windows_asm5.json)保留了范围与单项结果。

拟南芥复跑使用与原研究哈希一致的五份推断输入。48,010 条判定中 46 条变化，三条原有空位判定转为不确定，其中两条插入分散、一条目标残留过多。小麦数据接口检查时返回 HTTP 503，玉米数据清单未提供可直接用于本次验证的独立拷贝真值。两者均未纳入指标。详见[数据来源与适用范围](../studies/validation/external_v2.md)和[拟南芥报告](../studies/validation/external_v2_arabidopsis.json)。

## 复现与交付验证

在仓库根目录使用 Python 3.8 及以上版本。以下命令运行同一二进制的两种模式，包括原仓库的模拟套件。输出目录须尚未创建。若已编译上文基线提交，可追加 `--baseline /path/to/tevox-alpha2`，本次冻结比较使用该方式。

```bash
make
python3 studies/validation/challenge.py --tevox ./tevox --split holdout \
  --old-suite --output build/verify-holdout
```

- [评测定义](../studies/validation/challenge.md)、[冻结清单](../studies/validation/accuracy_v2/freeze.json)、[汇总结果](../studies/validation/accuracy_v2/summary.json)、[逐组记录](../studies/validation/accuracy_v2/runs.json.gz)与[旧套件记录](../studies/validation/accuracy_v2/original.json.gz)。汇总中的 SHA-256 针对解压后的 JSON。路径记录评测时的可执行文件和目录，本地复现时会改变。
- 留出集评测时显式传入 v2。通过后仅切换默认参数和帮助文案，推断规则保持冻结。用[常规安装版](../studies/validation/accuracy_v2/installed_replay.json)和[随附的 Linux 静态版](../studies/validation/accuracy_v2/linux_static_replay.json)各重新执行 382 次，覆盖困难集、压力案例、原套件及两组公开窗口。默认输出与显式 v2、旧版开关与原 alpha.2 的 6,494 张 TSV 表逐字节一致。版本和运行配置等元数据有变化，`run.json` 不计入该比较。
- Linux x86-64 通过 `make check`、`make asan` 和工作流测试。按仓库配置，ASan 与 UBSan 同查，泄漏检测关闭。macOS 打包脚本经过模拟测试。本轮没有在原生 macOS 执行构建。
- 留出结果已经公开。后续优化应另设独立批次进行确认。
