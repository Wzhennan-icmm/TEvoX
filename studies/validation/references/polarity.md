# 独立核查候选片段的演化方向

取 alpha.8 的 14 个预选区间，按文件顺序记为 P01–P14。另有 C103 来自 134 条候选表的第 103 行数据，单独探索。所有新增物种只用于旁证，不增加六物种树的样本量。完整片段或两端近接都只是序列构型，不能直接作为 TE 存在或确认空位。

## 输入和重放

用 [NCBI GenBank](https://ftp.ncbi.nlm.nih.gov/genomes/genbank/invertebrate/) 的公开组装和 [UCSC](https://hgdownload.soe.ucsc.edu/goldenPath/) 的基因模型。组装均通过 NCBI MD5，下载地址及 SHA-256 见 [输入表](polarity_inputs.tsv)。运行需要 Python 3.8 以上、bash、curl、sha256sum、NCBI BLAST+ 2.16.0 和 minimap2 2.30-r1287。使用与 alpha.8 完全相同的 [六份原始 FASTA](../real_tree/fly_inputs.md) 和解压后的 alpha.8 验证包，另建空输出路径。验证包内 priority.tsv、missing.tsv 和 pairs.tsv 需来自同一次运行。

```bash
s=studies/validation/references
python3 -B "$s/polarity_test.py"
bash "$s/polarity.sh" work/fly work/alpha8/TEvoX-validation work/polarity
```

1. 从 droYak2、droEre1 分别提取两侧各 400 bp。完整构型 F 保留中间片段，近接构型 J 拼接两翼。每组都以 BLASTN 搜索整个目标组装。每个来源单独要求一条跨过两界且左右各延伸至少 50 bp 的比对，E ≤ 10⁻⁸。边缘各 60 bp 内须有至少 40 个配对碱基，匹配比例至少 60%。两界附近 24 bp 范围的缺口列合计至多 12 列，单界坐标不确定范围至多 6 bp。F 还要求片段至少 80% 可配对，配对碱基至少 70% 一致，目标跨度为来源长度的 75%–125%。
2. 先按来源核查竞争。若两种构型都符合，或异位竞争者与最佳分差在 10 bits 以内，保留未知。相同构型、同一支架及方向的候选边界相差至多 25 bp 视为同一位置。只有两来源构型一致且反向校正后两界均相差至多 25 bp，才进入远端核查。原始两来源相对方向取自 pairs.tsv，旧物种空位状态不参与表决。
3. 两来源每侧跳过 500 bp，额外取 4,500 bp，以 alpha.8 的 minimap2 参数定位。每侧均要求最长合格主比对无并列、MAPQ 20–254、有至少 200 个配对碱基，方向及顺序匹配，外推位置偏差至多 2 kb。四侧均通过才保留。表中 ? 为欠缺证据或存在竞争，! 为跨来源或远端位置冲突。两者均无权赋予空位状态。
4. direct/panel.tsv 为两来源直接跨接，distal/panel.tsv 为加上远端核查的主结果。eligible.tsv 记录各合格命中，audit.tsv 给出每来源决定，flanks.tsv 可定位远端冲突。坐标为从零开始的半开区间。additional 和 additional-distal 为后续外群扩展，supplement 为 C103 的直接跨接检查。genes.tsv 为两原始组装与 UCSC xenoRefGene 及 droYak2 的 Augustus 区间交集，CDS 按外显子与编码边界相交计算。预测基因和跨物种投影可能有误，尤其不能将整条基因跨度视为编码区。

## 结果

* 主外群为 eugracilis、takahashii、suzukii 及原有 droAna2。外群完整同源段通过四侧核查的区间有 P04、P05、P06、P11、P14，其差异可能来自另一侧的缺失。P04 在上述前三个外群均有支持，P11 在前两个外群有支持。P06 在原三个黑腹果蝇近缘样本均出现远端冲突，其对应关系尤其不确定。
* P07 的 suzukii、P09 的 eugracilis 支持近接。原面板中，P07 只有 droSec1 通过近接核查，P09 有 droSec1 和 droSim1 通过。P09 在 takahashii 的近接命中有一侧远端冲突，其两来源的 xenoRefGene 预测还与 CG11594 非编码外显子重叠 39、54 bp。该区间值得追踪，仍缺完整 TE 证据。droAna2 在 14 处都未通过。其余七处外群未知。
* santomea、teissieri、orena 作为近缘物种核查片段分布，未充当判断演化方向的外群。P03 未在任何主目标通过完整核查。新组装回投的非唯一风险见[方案](design.md)，短区段相似不能消除此风险。
* C103 的两来源在 dm6 的 chr3R 约 29,236,582 有近接命中，同时在约 29,242,000 和 29,246,500 另有跨两端的完整同源段。在 droSim1 和 droSec1 都可检出完整同源段，所有四个主外群也有这样的命中。多个附近拷贝具有相似的片段与邻近序列。两个原面板非携带者的独立近接条件已不满足，所以 C103 停于直接检查，未推定其正交位置或演化方向。droYak2 的 Augustus 模型预测 C103 有 249/308 bp 重叠 CDS，但 xenoRefGene 仅重叠 2 bp，不能据此认定具体功能。
* 按同一套规则另测 biarmipes、elegans、ficusphila。biarmipes 支持 P04、P06、P11 的完整构型，ficusphila 支持 P04、P06 的完整构型。elegans 未通过任何一处。新增近接证据为 P10，来自两个携带者的跨接比对均落在 ficusphila 的 JAECXK010000775.1 切点 27,197,815，四个远端定位均通过。其原面板 dm6、droSim1、droSec1 也通过近接。合计七个外群下，5 处支持完整构型，3 处支持近接，6 处没有明确方向。P09 与 P10 都有至少两个原面板近接和至少一个外群近接。P09 还需解释邻域冲突。两者均不可凭此证明 TE 家族归属或独立插入。

上述外群判断取“至少一个外群通过且没有相反构型通过”作为探索性线索。对齐冲突和缺失独立列示。外群支系间的非独立性、区段重复、倒位、谱系特异的插入或缺失都可能干扰这一解释。被挑选的区间不能作为建树准确率的独立验证集。
