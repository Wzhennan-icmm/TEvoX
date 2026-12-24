# TEvoX alpha.20 复核指南

这轮研究独立评估宿主区块能否连接，以及 TE 参考的可疑片段是否更符合已剪接的编码转录本。两个命令都需要用户主动调用。原始调用矩阵、历史双排除和默认建树流程保持不变。

## 一次复算

将配套源码包和验证包解压到同一级，在源码根目录执行。需要 Bash、Python 3.9+ 标准库、gzip 和 cmp，使用一个新目录。Linux 可先在验证包目录运行 `sha256sum -c SHA256SUMS` 核对内容。

```bash
s=studies/validation/structure
v=../TEvoX-validation
bash "$s/replay.sh" "$v" check20
```

脚本以测量特征为输入，重算投影投票、接头、剪接边界、双向编码匹配、屏蔽、模拟统计、近亲回映和位点筛选，逐表核对本轮结果。包内没有原始组装、原始 TE 库或真实重建序列。比对、随机抽样及无命中搜索需从原始数据重做。验证包的 `screen/original` 取自 alpha.18 完整实测，沿用 alpha.17 的家族、坐标和双排除。历史 `ledger.tsv` 有 1,921 条，其中 110 条 ONE_SIDED 缺成对输入，保留其原判。其余 1,811 条进入重搜。严格组是其中 504 条。旧候选、重切和人为截短是另外三套对照，不能相加作独立样本量。

- [祖先区块](ancestral.md) 说明输入、方向、排除组、模拟、两套连接标准和原始数据生成。真实数据用 alpha.17 的 `split/outer.{tsv,fa}` 和 alpha.19 验证包，外群来自已定位窗口。
- [转录本测量](transcripts.md) 从 GCF 组装及 GFF 构造序列、比对和复核。输入摘要见 `transcripts/source.tsv`。
- [加标试验](spike.md) 和 [双向编码复核](spike_pairs_design.md) 列出两组基因的构建方法。首轮用来发现漏检原因，留出组使用另一批基因。
- [近亲回查](prospect.md) 在 22 个入选区间检验局部长短变化。三个近亲全部在目标分支内。
- [主规则](purify-design.md) 和 [附加比较](pairs-design.md) 分别说明预设的同名模式和后续的双向配对模式。

## 重新生成净化库

安装命令使用 `make install PREFIX="$HOME/.local"`。源码目录可直接用 Python 脚本。若只有验证包和与本次完全相同的原始参考库，可从已保存的转录本比对恢复派生库。命令将核对顺序、长度和逐条 SHA-256。

```bash
python3 -B scripts/tevox_purify.py --replay "$v/purify" --library library.fa --output clean
cmp clean/members.tsv "$v/purify/members.tsv"
cmp clean/exclude.txt "$v/purify/exclude.txt"
```

已有基因组和 GFF3 时，直接使用 `--host`，每个物种只提供一次。至少需要两个不同物种和 PATH 中的 minimap2。序列及注释支持未压缩或 .gz，GFF3 须包含带 ID 的 mRNA 以及通过 Parent 关联的 exon 与 CDS。基因标识优先取 mRNA 的 gene，其次取 Parent；转录本优先取 transcript_id，其次取 ID。产物取 CDS 的 product。缺少明确产物名称的记录不能触发自动屏蔽。应核对物种分组与基因标识是否唯一。该入口一次加载一个完整组装及其转录本，输出目录还含输入摘要、模型和比对审计。

```bash
tevox-purify --library library.fa --families members.tsv --exclude-refs exclude.txt \
  --host yakuba yakuba.fa yakuba.gff.gz --host erecta erecta.fa erecta.gff.gz \
  --output screened
```

有现成比对时可用 `--hits` 替代所有 `--host`。参考名以 FASTA 标题第一个字段为准，每个参考只能出现一次。排除表每行一个参考名，历史配对表中的排除标记和内置别名规则共同生效。真实复测使用如下目录约定，`b` 指向历史工作目录的共同上级。

```bash
bash "$s/transcripts_live.sh" "$b" measured
python3 -B scripts/tevox_purify.py \
  --library "$b/a15/mosaic/raw3/library.fa" \
  --families "$b/a17/TEvoX-validation/family/real/members.tsv" \
  --exclude-refs "$b/a15/mosaic/raw3/exclude.txt" \
  --hits measured/bundle/hits.tsv.gz --output clean
bash "$s/screen_live.sh" "$b" clean new-search
```

最后一条需要 C++17、make 和 alpha.16、alpha.17 的原始等位序列。它按原位点种子分别重搜五组，保留原边界审计，基因组组每位点至多 65,535 次置换。旧版部分上游已停位点还有诊断性重复检验。净化重跑只做正式检验，两次比较一律用正式处置列。

`--hits` 接受 TSV 或 TSV.gz，列顺序为

```text
reference start end strand species gene transcript identity aligned cds exons junctions product
```

每行对应一个局部比对片段。参考正链坐标从 0 开始、不含右端，strand 为转录本相对参考的方向。identity 按百分数输入，aligned 和 cds 分别是已配对列与其中的编码列数，exons 和 junctions 是覆盖的外显子数与获双侧支持的剪接接头数。应先拆分大缺口。相同物种的多个转录本不会凑足两物种。物种名需事先规范化，基因和转录本 ID 不能包含空白。工具不从名称推断独立物种，也无法单靠这张表验证上游比对的来源。

可选 `--orthologs pairs.tsv` 将配对条件改为要求两基因在给定的一对一清单中。表头依序为 `species1 gene1 species2 gene2`，按制表符分隔。跨不同物种对可复用基因。拒绝同种、重复和一对多的映射。两端仍需有明确产物和剪接证据。复算时可另给新配对表，未另给则沿用归档内的 `orthologs.tsv`。研究采用两向最佳长 CDS 比对并去掉有 TE 编码警示的配对，见 `paired/real/orthologs.tsv`。这套清单是筛查依据，不能独立确证基因正交性。

## 结果解释

`summary.tsv` 中 MASK 为实际屏蔽，REVIEW 只提示编码相似，PRESERVE_VETO 维持排除，NO_SIGNAL 表示未过本次筛查门槛。非排除参考仅遮盖合格双物种比对的交集，重叠区取并集。保留坐标，使用 N 隔断。每条受影响参考另建一条被排除的宿主竞争序列，仅保留屏蔽区内的原碱基。原家族若受影响，其成员在新搜索中拆开竞争，避免继续借用旧的等价关系。始终配套使用新 `library.fa`、`members.tsv` 和 `exclude.txt`。不能将带有竞争序列的 FASTA 单独用作阳性参考库。

`screen.py` 对齐每个面板的原始键、等位摘要及边界状态，按原正链坐标复核屏蔽重叠。屏蔽重叠、编码区冲突、强宿主竞争、赢家更换和上游未通过均不会产生新阳性。历史有强同向家族配对、没有排除或反证、至少两个外部组且同时通过家族复核的基因组候选才进入 `joint_review`。即使有这样的候选，也须逐一检验实际插入边界、连续外群接头和独立区块才能入树。程序不会自动修改树。

- `screen.tsv` 汇总两次搜索。decoy_best 表示得分最高的排除参考是宿主竞争序列，不要求它超过正库赢家。
- `loci.tsv` 逐行保留原赢家、区间、替补、排除竞争者及判定。`focus.tsv` 选取几何候选、旧同源线索、旧编码冲突、宿主竞争者、赢家或判定变化及屏蔽交集，不重复列严格子集。
- `support.tsv` 对真实名称屏蔽结果复核双向 CDS 和 TE 警示。`paired/metrics.tsv` 分开报告两种规则在两套加标面板上的表现。


## 离线报告

在源码根目录执行 `python3 -B studies/validation/structure/report.py ../TEvoX-validation report.html` 可以生成本次真实研究的离线报告。依赖 Pandoc。图形从本次验证包读取，正文来自配套的固定研究报告，不应用于其他数据集。
