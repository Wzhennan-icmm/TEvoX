# 真实物种组的参考拓扑与独立计分

以下是从已发表物种树抽取的两个参考子树。叶名用 UCSC 组装编号，分支只表达所选物种之间的关系。参考树不含距离和支持度。评测以实际参与推断的物种为准，在比较之前剪去参考树上其余物种。

## 灵长类

```text
(calJac4,((rheMac10,papAnu4),(ponAbe3,(gorGor6,(hg38,panTro6)))));
```

| UCSC 组装及说明 | 物种 | 组装名称 |
| --- | --- | --- |
| [hg38](https://hgdownload.gi.ucsc.edu/gbdb/hg38/html/description.html) | 人 *Homo sapiens* | GRCh38 |
| [panTro6](https://hgdownload.gi.ucsc.edu/gbdb/panTro6/html/description.html) | 黑猩猩 *Pan troglodytes* | Clint_PTRv2 |
| [gorGor6](https://hgdownload.gi.ucsc.edu/gbdb/gorGor6/html/description.html) | 西部低地大猩猩 *Gorilla gorilla gorilla* | Kamilah_GGO_v0 |
| [ponAbe3](https://www.ncbi.nlm.nih.gov/assembly/GCF_002880775.1) | 苏门答腊猩猩 *Pongo abelii* | Susie_PABv2 |
| [rheMac10](https://hgdownload.gi.ucsc.edu/gbdb/rheMac10/html/description.html) | 恒河猴 *Macaca mulatta* | Mmul_10 |
| [papAnu4](https://hgdownload.gi.ucsc.edu/gbdb/papAnu4/html/description.html) | 东非狒狒 *Papio anubis* | Panu_3.0 |
| [calJac4](https://hgdownload.gi.ucsc.edu/gbdb/calJac4/html/description.html) | 普通绒猴 *Callithrix jacchus* | Callithrix_jacchus_cj1700_1.1 |

[Perelman 等（2011）](https://doi.org/10.1371/journal.pgen.1001342)和 [Kuderna 等（2023）](https://doi.org/10.1126/science.abn7829)支持这一大类群关系。绒猴属阔鼻类，作为本组外群。其余狭鼻类中，猴科的两个代表与人科分开。人科内部首先分出猩猩，其次为大猩猩，人和黑猩猩组成一支。

[Scally 等（2012）](https://doi.org/10.1038/nature10842)在大猩猩基因组研究中观察到约 30% 的比较碱基表现出不完全谱系排序。人、黑猩猩、大猩猩之间的局部谱系可能偏离物种树，不能把单个位点的冲突直接判定为程序错误。该比例也不能直接套用到 TE 位点。UCSC 的 [ponAbe3 旧说明](https://hgdownload.gi.ucsc.edu/gbdb/ponAbe3/html/description.html)使用 *Pongo pygmaeus abelii*，上表按 NCBI 对同一 Susie 组装的现名列出。

## 果蝇

```text
(droAna2,((droYak2,droEre1),(dm6,(droSim1,droSec1))));
```

根据 [UCSC 历史发布表](https://genome.ucsc.edu/goldenPath/releaseLog.html)核对组装。

| 组装 | 物种 | 版本 |
| --- | --- | --- |
| dm6 | *Drosophila melanogaster* | BDGP Release 6 + ISO1 MT |
| droSim1 | *D. simulans* | WUGSC mosaic 1.0 |
| droSec1 | *D. sechellia* | Broad，2005 年 10 月 |
| droYak2 | *D. yakuba* | WUGSC 7.1 |
| droEre1 | *D. erecta* | Agencourt prelim，2005 年 8 月 |
| droAna2 | *D. ananassae* | Agencourt prelim，2005 年 8 月 |

参考 [Drosophila 12 Genomes Consortium（2007）图 1](https://doi.org/10.1038/nature06341)，以 *D. ananassae* 为本组外群。[Pollard 等（2006）](https://doi.org/10.1371/journal.pgen.0020173)指出 *D. yakuba* 和 *D. erecta* 成组的支持最强，同时观察到广泛的基因树冲突。这里将两者成组作为预先指定的比较标准。*D. simulans* 与 *D. sechellia* 在此子集中成组，更广的 [simulans 复合群研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC3409263/)还涉及 *D. mauritiana*、快速分化和基因交流，不能从本组树推断三者的完整分化顺序。

## 复现与解读

从本目录执行，使用 Python 3.8 以上标准库。将 `inferred.nwk` 替换为待评估的单棵 Newick 树文件。脚本直接解析拓扑，不读取 TEvoX 的距离、分支表或内部代码。

```sh
python3 test_score.py
ref='(calJac4,((rheMac10,papAnu4),(ponAbe3,(gorGor6,(hg38,panTro6)))));'
python3 score.py --reference "$ref" --tree inferred.nwk --output topology.json
```

若由于证据不足未生成树，按实际物种名单使用 `--taxa` 记录全部未解析。只有在确认分析正常完成且确实无可报告的内部分支时才采用此方式。运行错误、文件损坏和物种 ID 不匹配都应单独排查。

```sh
python3 score.py --reference "$ref" --taxa hg38,panTro6,gorGor6,ponAbe3 --output unresolved.json
```

- 输入树可含多分支、内部节点支持度、枝长、单引号标签及方括号注释。比较时忽略根位置、枝长和支持度，不额外按支持度筛选。各端至少两个物种的二分才计分，交换两端、调整叶序或剪枝后出现的重复二分仅计一次。分支清单只列较小一侧，同样大小时取字典序在前的一侧。
- `resolution` 为推断二分数除以 `n−3`，即该物种数下完全二叉无根树可具有的内部二分数。`precision` 和 `recall` 分别为共有二分占推断二分和参考二分的比率，分母为零时返回 `null`。兼容未解析参考分支的额外细分列入 `compatible_extra_sides`，和真正冲突的 `conflicting_sides` 分开。
- `rf_distance` 为两树非平凡二分集合的对称差大小，即多报与漏报数之和。`rf_normalized` 除以 `2(n−3)`。因此完全未解析树相对二叉参考树的归一化距离为 0.5，需结合解析率判断。
- 至多 24 个物种时穷举四元组，分别统计双方已解析且一致、已解析但冲突、仅推断未解析、仅参考未解析和双方均未解析。四元组之间共享分支，不能视为独立重复。本评测不检验定根是否正确、分化时间或支持度校准。
