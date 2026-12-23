# 果蝇候选位置的独立核查

`check_chains.py` 只读候选表和 UCSC 的六份两两 liftOver 比对。比较的是候选插入两侧的位置与方向。程序不读取物种树、家族标签或候选评分，也不把核查结果反馈给候选生成。dm3 是黑腹果蝇的旧版组装，在这里充当所有样本共用的坐标系。dm6 也通过独立的 dm3 到 dm6 文件进行坐标转换。

## 数据和命令

需要 Python 3.8 及以上版本的标准库。请先查阅 [UCSC 下载目录与授权条件](https://hgdownload.soe.ucsc.edu/goldenPath/dm3/liftOver/)和 [UCSC EULA](https://genome.ucsc.edu/license/EULA.pdf)。本仓库只记录公开下载地址和 SHA-256，不提供 chain 原件。以下命令在仓库根目录执行，下载部分使用 Bash 和 curl。

```bash
set -euo pipefail
study=studies/validation/distant
chains=work/chains
mkdir -p "$chains"
base=https://hgdownload.soe.ucsc.edu/goldenPath/dm3/liftOver
for target in Dm6 DroAna2 DroEre1 DroSec1 DroSim1 DroYak2; do
    file="dm3To${target}.over.chain.gz"
    curl -fsSL --retry 2 "$base/$file" -o "$chains/$file"
done
python3 -B "$study/test_check_chains.py"
python3 -B "$study/check_chains.py" --chains "$chains" \
    --calls candidates.tsv --output checked.tsv
```

脚本运行前会核对全部六份压缩文件的 SHA-256。任何一个文件缺失或字节变化均中止。五个非黑腹果蝇组装必须与候选表所用的 UCSC 版本完全相同。尤其不能直接替换成 droAna3、droEre2、droYak3 或 droSim2。输出使用新文件路径。

| 文件 | SHA-256 |
| --- | --- |
| [dm3ToDm6.over.chain.gz](https://hgdownload.soe.ucsc.edu/goldenPath/dm3/liftOver/dm3ToDm6.over.chain.gz) | `c555bfade052c339febae3d3b78e0f0fedcfcd4c4a74c86adcc0e27358662459` |
| [dm3ToDroAna2.over.chain.gz](https://hgdownload.soe.ucsc.edu/goldenPath/dm3/liftOver/dm3ToDroAna2.over.chain.gz) | `46c4870d57359d1ce0bc83ae89e1b6e8984c9d4ffd2bb2bee690b9bab08c9623` |
| [dm3ToDroEre1.over.chain.gz](https://hgdownload.soe.ucsc.edu/goldenPath/dm3/liftOver/dm3ToDroEre1.over.chain.gz) | `058b9268ad33295d8acd300b29686fc91b486ee7d97d1d6e0f023b9b549c0f45` |
| [dm3ToDroSec1.over.chain.gz](https://hgdownload.soe.ucsc.edu/goldenPath/dm3/liftOver/dm3ToDroSec1.over.chain.gz) | `c8137b5ba0076d2cfaf5f657f557b49287ec066a47816a1083f6125a64f71f10` |
| [dm3ToDroSim1.over.chain.gz](https://hgdownload.soe.ucsc.edu/goldenPath/dm3/liftOver/dm3ToDroSim1.over.chain.gz) | `d9a4e832891383ddf15e38b5b906977078f68c573c67a06d24b848cf3580dcd6` |
| [dm3ToDroYak2.over.chain.gz](https://hgdownload.soe.ucsc.edu/goldenPath/dm3/liftOver/dm3ToDroYak2.over.chain.gz) | `62b37d7d47671473d7aa249f463e7b0d6cb8d113fec39b7f2dd179720076e028` |

## 输入

候选表为带标题的制表符分隔文件。以下九列必需，顺序不限。附加列和行顺序均保留。

```text
source  source_contig  source_start  source_end  target  target_contig  target_start  target_end  strand
```

- `source`、`target` 用两个不同的 UCSC 组装名，取值为 dm6、droAna2、droEre1、droSec1、droSim1 或 droYak2。
- contig 名称和坐标须在原始组装中，均为 0 起始半开区间。空位点用 `target_start == target_end` 表示碱基间边界。传入局部窗口时应先恢复原组装坐标。
- `strand` 为源和目标之间的相对方向，取值为 `+` 或 `-`。两个组装相对 dm3 都为反向时，相对方向为正向。

## 锚点与判定

在源端区间 `[s,e)` 左侧取 `[max(0,s−100),s)`，右侧取 `[e,e+100)`。每个碱基先经相应 chain 反查到 dm3，再经另一份 chain 正查到目标。只采用比对块内有对应碱基的位置，跳过所有间隙。目标点还要能唯一逆映射回同一 dm3 碱基和方向。任何使用到的源或目标位置出现多重映射均单列为多义，不根据候选位置挑选最接近的路径。

对每侧的每个成功映射，记源碱基为 p、对应目标碱基为 q、当前源边界为 b。正向预测边界为 `q + b − p`，反向为 `q + 1 + p − b`。加一用于在反向链上把碱基转换成半开区间边界。每侧至少需要 20 个可用碱基，取该侧全部预测的中位数。两侧在 dm3 和目标上都须方向相容、顺序正确且互不交错。对于正向候选，源端左、右界分别对应目标的 start、end。对于反向候选，分别对应 end、start。零长度目标的两个预测都与同一点比较。

| 追加列 | 含义 |
| --- | --- |
| `chain_left_bp`、`chain_right_bp` | 两侧能唯一经过坐标转换的源端碱基数 |
| `chain_contig`、`chain_strand` | 两侧一致支持的目标 contig 和相对方向 |
| `chain_left_pos`、`chain_right_pos` | 按源端左右顺序列出的预测目标边界，反向时左界可大于右界 |
| `chain_max_error` | 预测和候选两端绝对偏差的较大值，仅在目标 contig 与方向一致时计算 |
| `chain_100`、`chain_500` | 两种容差的独立判定，恰好等于门槛时通过 |
| `chain_reason` | 多义、证据不足、方向、顺序、contig、位置偏差等细分原因。POSITION 表示未通过 100 bp，仍可能通过 500 bp |

每个容差下分别报告 `MATCH`、`CONFLICT`、`UNAVAILABLE` 和 `AMBIGUOUS`。点号表示该数值无法给出。含多义映射或者单侧锚点内部存在相互矛盾的路径时优先记为多义，随后检查是否两侧均达到最少碱基数。两侧都有足够证据时，如果路径之间冲突、顺序不符、目标 contig 或链方向不符，或任一边界超出容差，则记为冲突。只有两侧均通过才记为一致。

建议同时报告总数、四类计数、可对照比例和可对照中的一致比例。可对照数只包括 MATCH 与 CONFLICT。若为零，一致比例应标为未定义。没有证据和存在多义均不能当成正确。可对照位点可能偏向保守区域。chain 与候选共用同一批组装，位置一致只提供另一种比对来源的支持，不能证明插入同源或目标为空。核查也不排除多拷贝、装配错误或祖先多态。
