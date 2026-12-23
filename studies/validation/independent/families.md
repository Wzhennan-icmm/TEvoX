# 排除 DNAREP1_DM 的家族与连锁敏感性分析

本分析从 [alpha.7 的位点证据表](../orthology/README.md) 或同格式的新表重建插入树。输入仅需各样本的 0、1、未知状态，家族和坐标。旧表的分支栏被忽略，程序不接收参考树。所有诊断沿用同一份已重建的位点，无法反映重新比对或重新注释产生的差异。

## 复现

在仓库根目录运行。默认使用 Python 3.8 及以上版本的标准库，输出路径须为新文件。将 `bundle` 指向解压后的 alpha.7 验证包。

```bash
set -euo pipefail
s=studies/validation/independent
bundle=TEvoX-validation
mkdir -p work/without-dnarep
python3 -B "$s/test_families.py"
for mode in strict plus; do
    out="work/without-dnarep/$mode"
    python3 -B "$s/families.py" --evidence "$bundle/evidence-$mode.tsv" \
        --output "$out.json" --matrix "$out.matrix.tsv" --states "$out.states.tsv"
    python3 -B scripts/tevox_tree.py --states "$out.states.tsv" --method insertion \
        --bootstrap 2000 --seed 41 --output "$out-replay"
    cmp "$out.matrix.tsv" "$out-replay.matrix.tsv"
done
```

`--matrix` 和 `--states` 均可选。两个文件只保留去除家族后仍满足至少两个存在和一个确认空位的位点。简化状态表仅供重算插入树，已通过上游过滤，无法重复原始状态表的全部质控。原始成员列中有对应样本记录的存在写为直接注释，其余存在按投影记录。使用默认的全部存在判定。树命令按状态组合顺序抽样，家族分析按位点 ID 顺序抽样，使用相同种子仍会有抽样波动。

## 过滤和计数规则

- 输入列为 `locus_id`、4–7 个样本列、`families` 和 `positions`，另可包含 alpha.7 的 `unique_split_in_single_optimum`、`new_calls`、`original_members`、`merged_groups`。样本列用 `1`、`0`、`?` 表示存在、确认空位和未知。每个确定状态都须有一个形如 `sample/contig:start-end` 的区间，半开坐标从 0 起，切点允许起止相等。多个位置以逗号分隔。
- 家族来自直接成员标签。整个位点含任何 DNAREP1 标签时排除，大小写和常见分隔符差异均计入。对其余逗号分隔的标签统一大写，合并 LTR 与内部区段的常见后缀 `_LTR`、`_I`、`_I-int`、`-int`。缺失、歧义或规范化后出现多个不同家族的位点也排除。原名映射和剔除列表见 JSON 的 `filtering`。家族数表示不同的注释标签组。不同名称仍可能有共同来源，例如 hAT-1N_DP 与 hAT-1_DP，不能据此断定家族在生物学上相互独立。
- 调用 `infer_insertion` 穷举有根二叉树，报告所有最优树共有的非平凡无根二分。二分用较小侧名称标识，等长时取字典序较小一侧。每个字符在每棵最优树上都只能放到这一条边时，它的 ID 才属于 `unique_in_all`。只在部分最优树上唯一时标为 `unique_in_some_only`。`families_in_all` 列出前一类位点的家族及 ID。多棵最优树各自唯一支持数的最小值 `min_unique_loci` 有时大于共同 ID 数。
- 使用种子 41，各自进行 2,000 次有放回抽样。逐位点抽取有信息位点。连锁抽样使用任一物种任一已知位置上相距不超过 50 kb 的区间连通分量，包含投影和确认空位。家族抽样按规范化后的家族等概率抽取整组成员。后两种均抽取与原单元数相同的单元数，所含位点数可变。每次重拟合，重复抽中的位点按抽样次数计数。另逐一去除每个剩余家族，对全部余下位点重建最优树和位点归属。
- `bootstrap` 包含所有可能的非平凡无根二分，包括全样本未出现的竞争划分。`support_pct` 沿用 alpha.7 的每棵最优树各自至少有 3 个唯一位点条件。`common_support_pct` 要求各最优树拥有共同的至少 3 个唯一位点。分母均为全部 2,000 次重复。`stability` 按[设计](design.md)使用后者，要求三种支持率均至少 70%，全样本在所有最优树上至少有 3 个共同唯一位点且涉及至少 3 个家族，去除任一剩余家族后仍有合格分支。缺乏信号的输入不报告稳定划分。

## 去掉 DNAREP1_DM 后的 alpha.7 基线

| 原始证据 | 有效位点 | 排除 | 余下 | 家族 | 连锁块 |
|---|---:|---:|---:|---:|---:|
| 严格断点 | 147 | 80 | 67 | 33 | 60 |
| 普通断点 | 234 | 122 | 112 | 40 | 99 |

下表使用共同唯一位点判据。三物种指 dm6、droSec1、droSim1。未进入全样本最优共识的分支仍列出其重采样支持。

| 输入 | 分支一侧 | 位点 % | 连锁块 % | 家族 % | 达标 |
|---|---|---:|---:|---:|---|
| 严格 | droSec1 + droSim1 | 99.90 | 100.00 | 99.35 | 是 |
| 严格 | 三物种 | 65.70 | 67.05 | 62.05 | 否 |
| 严格 | droEre1 + droYak2 | 3.50 | 4.20 | 3.80 | 否 |
| 严格 | droAna2 + droEre1 | 61.55 | 59.40 | 59.25 | 否 |
| 普通 | droSec1 + droSim1 | 99.70 | 99.80 | 99.10 | 是 |
| 普通 | 三物种 | 84.25 | 84.15 | 85.85 | 是 |
| 普通 | droEre1 + droYak2 | 64.10 | 62.60 | 61.95 | 否 |
| 普通 | droAna2 + droEre1 | 23.90 | 24.30 | 22.40 | 否 |

严格断点的最优树把 droEre1 与 droAna2 放在一起，仅 3 个唯一位点，三种支持率均小于 70%。普通断点的最优树有 13 个位点唯一支持 droEre1 与 droYak2 成组。其中 TART_DV 占 7 个，hAT-1N_DP 占 2 个，hAT-1_DP、DOC3_DM、FB4_DM、PROTOP_B 各 1 个。再删除 TART_DV 涉及的全部 19 个位点，余下 93 个位点产生两棵并列最优树，目标分支未出现在共识中。因此普通断点的全样本成组也未达稳定条件。

| alpha.7 输入 | SHA-256 |
|---|---|
| evidence-strict.tsv | `329988feb52829cda2e9c89a0beb255058a1772221425b3b98a11dad7b51cefe` |
| evidence-plus.tsv | `3ff808f69e5581de8f0fcae7aa6ce292c979e07eee2b72aaa6f77910e7853dac` |
