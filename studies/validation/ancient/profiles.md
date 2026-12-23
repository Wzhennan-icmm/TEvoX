# 果蝇古老 TE 的 Dfam 模型复核

**P09、P10 的 TE 来源仍未确认。** 在 alpha.9 的 134 个区间中，整理过的 Dfam 模型没有检出可重复的新家族。另对独立 indel 面板做交叉遮蔽，未改变任何位点。两项分析的结果均不向 TE 建树矩阵增加字符。

## 检索范围

从 [Dfam 的家族接口](https://www.dfam.org/api/families?format=summary&clade=7215&clade_relatives=both&include_raw=false&limit=10000) 获取果蝇属及其祖先和后代分类群的整理模型。逐条核对 [Dfam 4.0 人工整理版 EMBL](https://www.dfam.org/releases/Dfam_4.0/families/Dfam-curated_only-1.embl.gz) 的 accession 和版本。发布方的 MD5 为 `bdb4c9d69c9f287c32c1a219d75c5c12`，本次下载吻合。[模型清单](profiles_models.tsv) 保存 394 条 DNA HMM 的版本、名称、类别、阈值、长度、建模序列数和逐条 SHA-256。按检索顺序合并的 HMM 文件 SHA-256 为 `14c6ba7bfb7384eac5fa67c7b5129e49dd2cbe918af032b1c6a7650a59aa6017`。

其中 370 条属于 LTR、LINE、DNA、RC 或 SINE 类，24 条为卫星、rRNA 或未分类模型。有些模型来自同一元件的 LTR 或内部片段。模型数不能代表独立家族数。模型以已知重复序列为基础，也可能与物种特异库或旧注释共享训练数据。

按[筛查设计](profiles_design.md)，nhmmer 3.3.2 双链检索，固定 `-Z 1`，大于实际序列总长。主检索使用默认启发式过滤。在优先区间及其打乱序列上另用放宽的 F1、F2、F3 阈值。报告 E ≤ 0.01 的局部匹配。强匹配要求单段覆盖 ≥60%，分值达到模型 GA 阈值，且 E × 394 × 2 ≤ 0.05。这里 E 已按目标库大小计算，后两个因子计入模型数和两次检索。缺少 GA 的 3 个模型仅报告。DNAREP1、DINE-1、INE-1 和 TART 别名及强匹配被排除家族对照的模型均不能提供新家族证据。六份组装只用于检查重现性。

## P09 和 P10

[完整筛查](profiles_summary.tsv)覆盖两物种旧组装的 268 条候选序列和四份新组装的 516 条投影。784 条候选中没有达到报告阈值的匹配。独立放宽过滤后，14 个优先区间的 80 条序列和 28 条打乱序列仍没有匹配。

随后对 P09 和 P10 做[探索性无预筛复核](profiles_diagnostic.tsv)。同一物种同一位点的三份序列完全相同。对四条不同的原始序列及其四条打乱对照显式展开正反链，用 `hmmsearch --max` 对全部模型打分。对每一模型取每个物种两个方向中最高的单域分值，再取两个物种中较低者。表中列出跨模型的最大值。

| 位点 | 原始序列配对分值，bit | 单次打乱对照，bit |
|---|---:|---:|
| P09 | 2.7 | 1.4 |
| P10 | 1.8 | 2.7 |

两个物种各自最高分模型在两处都不一致。排名结果分值很低，单次打乱也可得到类似数值。此处仅展示报告的域分值，不能将 nhmmer 的显著性校准套用于另一种搜索，也不能从单次打乱估计假阳性率。最高分记录的名称不构成家族注释。

## 已标注片段的附加检出

沿用 [alpha.9 对照](../references/library.md)，每类两物种各抽取 50 条。下表的“同名”要求严格命中的 Dfam 模型中至少有一个名称与旧注释完全一致，忽略大小写。最后一列保留原先任意参考的强命中，再加原先漏检且本次同名强命中的片段。详见[逐类汇总](profiles_recovery.tsv)。

| 旧标签 | alpha.9 强命中 | Dfam 任意强命中 | Dfam 同名强命中 | 同名补回 | 合并检出 |
|---|---:|---:|---:|---:|---:|
| 其他家族 | 83 | 82 | 59 | 7 | 90 |
| DNAREP1_DM | 90 | 96 | 96 | 8 | 98 |
| TART_DV | 7 | 0 | 0 | 0 | 7 |

对其他家族还有一条补充命中只匹配不同名称，未计入补回。82 条任意强命中中另有 5 条仅严格匹配 DNAREP1_DM，旧标签为 ISFUN1、P_DG 或 PENELOPE。排除后剩 77 条可供检查。旧标签有误差，同名模型之间也可能共享序列。合并检出仅衡量对照覆盖，不能推算未标注区间的家族准确率。库中有 TART-A、TART-B1，缺少 TART_DV 同名模型。因此无法排除退化的 TART 相关序列。

## 独立 indel 对照的交叉遮蔽

在[两个额外面板](profiles_mask.tsv)中，对每个长等位序列采用放宽的 nhmmer 过滤。任何模型命中 E ≤ 0.01 即屏蔽整个区间，包含被排除家族和非 TE 模型。17 个长 indel 的 39 条序列与 1,733 个短 indel 的 3,809 条序列各有 0 个命中。短面板的实际序列仅 10–76 bp，检索能力有限。均保留为来源未确认的 indel。

## 复现

在源码根目录运行。变量 `p` 指向验证包中存放 `targets.tsv`、`hits.tsv`、`controls.tsv` 和 `scores.tsv` 的 profiles 目录。重放只需要 Python 3.8 以上版本。

```bash
set -euo pipefail
s=studies/validation/ancient
p=TEvoX-validation/profiles
python3 -B "$s/profiles_test.py"
python3 -B "$s/profiles.py" --replay "$p" --output work/profile-replay
for f in summary recovery diagnostic loci blocked; do
    cmp "work/profile-replay/$f.tsv" "$p/$f.tsv"
done
```

完整检索需要 curl 和 HMMER 3.3.2 的 nhmmer、hmmsearch。先按 [alpha.9 报告](../references/library.md)生成 queries.fa 及同目录中的 queries.tsv、controls.tsv，再准备本轮 indels 和 short 两个目录中的 queries.fa。若在线接口改变了排序或版本，校验将终止。此时可将符合清单的模型按顺序写入 work/profile-cache/models.hmm，然后省略 `--download`。验证包未包含 HMM 和原始序列。

```bash
set -euo pipefail
s=studies/validation/ancient
python3 -B "$s/profiles.py" --queries work/library/results/queries.fa \
    --work work/profile-cache --download --output work/profiles
python3 -B "$s/profiles_mask.py" --indels work/indels/queries.fa --short work/short/queries.fa \
    --work work/profile-cache --output work/profiles
for f in summary recovery diagnostic mask; do
    cmp "$s/profiles_$f.tsv" "work/profiles/$f.tsv"
done
```
