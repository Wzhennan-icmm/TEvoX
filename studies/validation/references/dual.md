# 同时去掉 DNAREP1_DM 和 TART_DV 的六果蝇对照

这组分析冻结 [alpha.8 的证据表](../independent/README.md)，衡量去除两个家族后其余位点能提供多少信息。14 个优先区间没有作为假定的插入加入对照。构建新注释和验证新组装是独立步骤。在已知目标分支后挑选的候选即使获得验证，后续树检验也应注明选择偏差。

## 复现

在仓库根目录使用 Python 3.8 或更新版。可从本版验证包中的 dual 目录重放，或将第一行建树命令中的 `--replay TEvoX-validation/dual` 换为 `--bundle work/alpha8/TEvoX-validation` 使用原版验证包。使用新的输出目录。

```bash
set -euo pipefail
python3 -B studies/validation/independent/test_families.py
python3 -B studies/validation/references/dual.py --replay TEvoX-validation/dual --output work/dual
cmp work/dual/results.tsv studies/validation/references/dual-results.tsv
```

每组的 evidence.tsv 和 alpha8.json 分别保存输入和单家族排除基准。脚本首先检查仅剔除 DNAREP1_DM 的 JSON 与原报告逐字节一致，再同时去掉两个家族并核对全样本最优结果是否和上次逐一家族剔除 TART_DV 的结果一致。在原表中已经没有 TART_DV 时，全样本结果须保持一致。重新计算连锁块、全部最优树、逐家族删除和三类重采样。六份输入中没有剩余带 TART 字样的有效标签，因此再去掉所有显式 TART 标签，矩阵也不会改变。仅凭名称不能识别漏注释或异名同源的元件。

要在同格式的自定义证据表上独立重建，可以运行下列命令。简化的状态表只用于重建树，省略的质控字段会触发建树程序提示。

```bash
python3 -B studies/validation/independent/families.py \
    --evidence TEvoX-validation/dual/combined/evidence.tsv \
    --exclude-family DNAREP1_DM --exclude-family TART_DV \
    --output work/families.json --states work/filtered.states.tsv --matrix work/filtered.tsv
python3 -B scripts/tevox_tree.py --states work/filtered.states.tsv --method insertion \
    --outgroup droAna2 --seed 41 --bootstrap 2000 --output work/tree
cmp work/filtered.tsv work/tree.matrix.tsv
```

`families.py` 默认沿用 alpha.8 的 DNAREP1_DM 排除规则。`--exclude-family` 每次接收一个名称，可重复。家族名忽略大小写，沿用[名称规范化规则](../independent/families.md)，并识别 TART_DV 的常见分隔符变体及 I、INT、INTERNAL、LTR 后缀。TART_DV2 和 TART_DM 保持独立。任一直接成员命中排除名单，即在建树和抽样前排除整个位点。若同时命中多个名字，剔除原因优先记 DNAREP1_DM，其余按字典序记录第一个。排除作用于已构建的图，保留原始基因组及其比对。

## 结果

按[上轮判据](../independent/design.md)，全样本的全部最优树需要有至少三个相同的唯一支持位点，来自至少三个不同家族。以种子 41 对有信息的位点、50 kb 连锁块、完整家族各有放回抽样 2,000 次，要求三个支持率都达到 70%，再分别移除任一剩余家族仍有合格分支。

下表只列出 *D. yakuba* 与 *D. erecta* 所在一侧的划分。每组 25 条候选划分的完整结果保存在 [dual-results.tsv](dual-results.tsv)。最后两列由单独实现的集合枚举程序计算。将 945 棵有根二叉树按是否显示该无根划分分组，分别统计每组能解释的最大位点数，再核对两组最高得分、最优树数量和共识与建树程序的一致性。参考物种树只在拟合完成后用于评分。

| 旧证据表 | 位点 | 家族 | 位点 % | 连锁块 % | 家族 % | 显示划分 | 未显示划分 |
|---|---:|---:|---:|---:|---:|---:|---:|
| strict 严格断点 | 62 | 32 | 5.00 | 5.00 | 5.05 | 55 | 56 |
| plus 普通断点 | 93 | 39 | 46.20 | 48.95 | 39.75 | 68 | 68 |
| masked 复核外群空位 | 59 | 31 | 3.50 | 2.85 | 3.15 | 52 | 53 |
| quality 再检查本体和共识 | 45 | 26 | 0 | 0 | 0 | 41 | 41 |
| refined 全部局部重判 | 20 | 14 | 0 | 0 | 0 | 20 | 20 |
| combined 联合复核 | 49 | 27 | 0 | 0 | 0 | 44 | 45 |

普通断点先从 234 个信息位点中去掉 122 个 DNAREP1_DM、19 个 TART_DV 位点。两棵并列最优树都解释 68 个位点，其中 62 个重合，各有 6 个位点仅能由其中一棵解释。含目标划分的那一棵单独解释 TEL065525、TEL086130、TEL098377、TEL108397、TEL156694 和 TEL186360。前五个在 [alpha.8 断点检查](../independent/extra_search.md) 的 ordinary.tsv 中同时出现切点残余和 TE 本体冲突，最后一个的 FB4_DM 共识区间不重叠。这些差异说明旧的宽松证据对质控敏感，不能将它们均视为确证的分支特异插入。

联合复核表原先已无两个目标家族。仅 HOBO、BAGGINS1、TRANSIB2 的三个信息位点同时在 yakuba 与 erecta 阳性，且都涉及其他阳性物种。两棵显示该划分的最佳树各解释 44 个位点，未显示的最佳树可解释 45 个。重采样为 0% 意味着没有一次达到共同唯一位点门槛，不能据此估计物种实际为姐妹群的概率。

普通模式稳定保留了参考树中的两个划分，严格模式和联合复核分别稳定保留一个，三者均无错误划分。联合复核的 simulans 与 sechellia 分支具有 27 个共同唯一位点，来自 18 个家族，三类支持率为 85.90%、86.20%、88.10%。各组完整建树结果和独立物种树评分见 tree.tree.nwk 与 score.json。树图的常规支持率与严格重采样口径不同，详见[家族分析](../independent/families.md)。

## 文件解读

- results.tsv 每行是一组输入的一个无根划分。stable 表示通过全部预定检查，retained_tree 和 matched_tree 分别表示常规建树报告保留该划分和保留的划分与参考物种树吻合。
- families.json 记录每个排除原因对应的位点、家族标签、连锁块、最优解共有的唯一位点、逐一删除家族的敏感性、三类重采样计数和所有未通过的门槛。
- focal.tsv 在筛选后的矩阵中逐位点列出两类最优解共有的相容信息。fit_with / trees_with 表示显示目标划分的一组最优树中可解释该位点的树数与该组最优树总数，fit_without / trees_without 对应未显示目标划分的一组。这里的相容性并不要求唯一插入位置。
