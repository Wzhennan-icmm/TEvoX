# 用 dm6 直接比对核查果蝇投影位置

`audit_direct.py` 对 `probes.tsv.gz` 中 dm6 与 droSim1、dm6 与 droSec1 之间的四个方向逐行核查。推断使用 dm3 到各样本的链。核查只读取两份未参与该次推断的 dm6 直接链，不经过 dm3，也不读取物种树、推断代码或位点合并结果。反向查询采用同一份直接链的逆映射。

这两份链与推断链均来自 UCSC，使用相同的基因组组装，部分比对证据和误差可能共有。直接链提供位置复核，独立性有限。两侧位置一致不能证明 TE 同源、本体存在或空位真实。每行代表一次有方向的候选投影，包含双向投影、同一来源的不同目标以及可能在后续步骤被拒绝的投影。行数不能用作独立位点数或物种树准确率的分母。

## 复现

使用 Python 3.8 及以上版本的标准库，在仓库根目录执行。将 `manifest` 设为生成投影时实际使用的[合并标注清单](fragments.md)，将 `probes` 设为相应的投影文件。程序按 `source` 和 `member` 从 BED 恢复源端坐标，原始未合并的清单与合并后的清单不能互换。输出须为新文件。

请先查阅 [UCSC 下载条件](https://hgdownload.soe.ucsc.edu/goldenPath/dm6/liftOver/)和 [UCSC EULA](https://genome.ucsc.edu/license/EULA.pdf)。脚本检查压缩文件的 SHA-256。仓库不分发直接链。

| 文件 | SHA-256 |
|---|---|
| [dm6ToDroSec1.over.chain.gz](https://hgdownload.soe.ucsc.edu/goldenPath/dm6/liftOver/dm6ToDroSec1.over.chain.gz) | `a6fdf4093e717241cbdb245d9e7263faec9b7c72e138b7ccaefbd5dc85415c1b` |
| [dm6ToDroSim1.over.chain.gz](https://hgdownload.soe.ucsc.edu/goldenPath/dm6/liftOver/dm6ToDroSim1.over.chain.gz) | `5e4ce83a57bd5fe1f79ce538948debb623b327f77f00b854143cc6d51f945065` |

```bash
set -euo pipefail
manifest=work/run/merged/genomes.tsv
probes=work/run/merged-strict/probes.tsv.gz
chains=work/chains
mkdir -p "$chains"
base=https://hgdownload.soe.ucsc.edu/goldenPath/dm6/liftOver
for file in dm6ToDroSec1.over.chain.gz dm6ToDroSim1.over.chain.gz; do
    curl -fsSL --retry 2 "$base/$file" -o "$chains/$file"
done
python3 -B studies/validation/distant/test_check_chains.py
python3 -B studies/validation/orthology/audit_direct.py \
    --chains "$chains" --manifest "$manifest" --probes "$probes" \
    --output work/direct.tsv
```

## 判定规则

沿用[上一轮双侧位置核查](../distant/checks.md)的逐碱基投影和评分函数。评分函数的首步使用源坐标本身，第二步使用直接链。源端半开区间左右各取外侧 100 bp，比对间隙跳过。每个已映射碱基须能唯一逆映射到同一源碱基及方向，任一端出现多重映射或同侧路径矛盾时整行记为 `AMBIGUOUS`。任一侧可用碱基不足 20 个时记为 `UNAVAILABLE`。其余投影检查两侧方向、顺序和目标 contig，并以各侧推算边界的中位数对照目标端 `start` 和 `end`。反向链交换边界。空位投影保留记录中的两个边界，两者相等时均对照同一点。

输出保留候选原列和行顺序，补充 `source_contig`、`source_start`、`source_end` 及上一轮定义的 `chain_*` 各列。两个边界的最大偏差不超过 100 或 500 bp 且其他检查通过时，相应的 `chain_100` 或 `chain_500` 为 `MATCH`。有明确矛盾时为 `CONFLICT`。标准输出分别按投影类别及方向统计。可核查数仅含匹配与冲突，一致比例只在可核查行上计算。

## 合并标注的六物种试验

本次输入的解压后投影表 SHA-256 为 `261f17a57e3774e06b509b4eb1be11a2c2b39422de0eeb1b7079b83c3c44c0e4`。27,945 条投影中有 3,571 条属于上述四个方向。可核查 3,435 条，占 96.19%。

| 投影类别 | 总行数 | 多义 | 证据不足 | 100 bp 匹配 | 100 bp 冲突 | 500 bp 匹配 | 500 bp 冲突 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 已标注存在 | 213 | 36 | 8 | 162 | 7 | 169 | 0 |
| 未标注存在 | 2,859 | 65 | 5 | 2,772 | 17 | 2,786 | 3 |
| 空位候选 | 499 | 20 | 2 | 477 | 0 | 477 | 0 |
| 全部 | 3,571 | 121 | 15 | 3,411 | 24 | 3,432 | 3 |

100 bp 容差下可核查行的一致比例为 99.30%，500 bp 下为 99.91%。三个超过 500 bp 的偏差均来自未标注存在投影，涉及两个 dm6 源成员。空位候选中另有 22 条缺少唯一、充分的定位证据，不能计为通过。可核查的近缘物种及保守区段可能更容易比对，这些比例不宜外推到其余物种对。
