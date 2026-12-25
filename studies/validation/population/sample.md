# 混样、品系与原始记录的独立性

## 三份组装与同一个品系

[NCBI BioSample SAMN15573791](https://www.ncbi.nlm.nih.gov/biosample/SAMN15573791) 与
[BioProject PRJNA647028](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA647028) 表明，
GCF_016746365.2 与 SRR12277927 来自 Tai18E2 实验室品系约 600 只雌蝇的混池。
该材料订自果蝇种源中心，编号为 **14021-0261.01**。
[另一份组装的 SAMN16729707](https://www.ncbi.nlm.nih.gov/biosample/SAMN16729707)
标有相同编号。[droYak2](https://hgdownload.soe.ucsc.edu/goldenPath/droYak2/bigZips/)
是 2005 年华盛顿大学发布的组装。
[12 种果蝇基因组论文补充材料 §1.1](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnature06341/MediaObjects/41586_2007_BFnature06341_MOESM272_ESM.pdf)
也将该项目的 *yakuba* 材料记为 Tai18E2、14021-0261.01。
按共同品系来源处理三份组装。分开取材、实验室传代或组装差异可以造成状态差异。
不能将它们计为三个自然群体。混池中两种分子长度共存无法判定单个个体是否杂合，
也无法从仅有的定向预筛读段估计群体等位频率。

## 孔号与技术分段

[PacBio 文件说明](https://pacificbiosciences.github.io/pbcore/pbcore.io.html)
及 [NCBI 提交格式](https://www.ncbi.nlm.nih.gov/sra/docs/submitformats/)
描述了 RS II 每次芯片采集（movie）的三个 bax 分片。同一次采集中同孔产生的多条子读段按一个测序孔计。
SRR12277927 的 NCBI 原始文件清单含 16 个采集标识、48 个分片。
归档共 2,615,712 行，每片对应 54,494 行的假设可由保留的孔号检验。
以清单原有顺序编号，取第 i 段对应文件名中的分片号 p，从 1 开始。
预测孔号为 (p−1) × 54,494 + (行号−1) mod 54,494。

前 653,928 行中通过宿主预筛的 7,116 条记录全部满足上述关系。
前 12 段对应分片号依次为 1、3、2、1、3、2、1、2、1、2、3、3。
由此可排除“每连续三段恰为一张芯片”的解释。前缀等于四个芯片的记录量。
按档案列表顺序可推测涉及 7 个采集批次，但交换分片号相同的文件也能保持上述孔号关系。
**没有直接的逐记录采集标识。** sections.tsv 的 inferred_movie 只用于条件分析，
主分析按运行号与孔号保守归并，可能低估不同采集批次间重复孔号的分子数。
两处焦点各自通过原筛查的不同记录之间未发现重用孔号。

## 额外的技术段敏感性检查

仅用 alpha.22 原始长度筛查结果。按位点和 SRA 行号合并，敏感性分析排除一个
spot 有多条合格比对的情况。F0023 的 636600 号同时有正反向长型比对，因此排除。
再逐一去掉包含相应证据的技术段，记录两种长度是否各有至少三条且正反向均有支持。
此处的反向长度仍需通过本轮更严格的短型和宿主检验。

| 位点 | 长型与反向长度记录 | 反向长度所在段 | 技术段留一通过 | 推测采集批次留一通过 |
|---|---|---|---|---|
| F0023 | 9 与 3 | 5、8、8 | 5/7 | 3/5 |
| F0024 | 4 与 4 | 5、8、9、12 | 4/6 | 4/6 |

F0023 的反向长度记录集中在两段。F0024 的长型反链记录仅在第 5 段，
反向长度的反链记录仅在第 12 段。各次留一使用高度重叠的记录，结果反映批次敏感性，
不能当作重复试验的成功概率。support.tsv 记录逐条证据，omit.tsv 记录留一结果。

## 其他材料

- 同一样本有独立平台的 Illumina 运行 SRR12340897。SAMN15573791.tsv 内为两份 FASTQ 文件。
- [SAMN20511701](https://www.ncbi.nlm.nih.gov/biosample/SAMN20511701) 有四个同品系 PacBio 运行。其中 SRR15312079 的原始采集标识始于 2016 年 9 月，
  与本次 16 个 2017 年 3 月的采集标识均不同。两个 ONT 样本 SAMN37596501、
  SAMN09209242 也是 14021-0261.01。本轮已单独完成四个 PacBio 运行的实测，结果见 batch/runs.tsv。未将两个 ONT 档案算成读段支持。
- [PRJNA310215](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA310215) 使用另一个品系
  NY73PB 的雌蝇混池。旧 ENA 目录包含 22 个该样本的长读运行。
  [PRJNA215876](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA215876) 覆盖来自喀麦隆和
  肯尼亚的 20 个株系。[作者](https://evolscientist.com/FastQDownload.html) 曾提示部分
  SRA BAM 文件的配对及标记信息有问题。本次未确认能按坐标读取的对应 BAM 和索引。
- samples.tsv 仅统计旧 ENA 长读目录，OTHER_LABEL 表示标签不同，无法据此断定材料彼此独立。
  来源见 sources.tsv。样本目录核查本身不产生读段支持。

## 复算

在源码包根目录运行。主复算使用原始文件列表、旧 ENA 目录、记录编号和比对摘要。
网页来源及样本对应需单独核对。

```bash
s=studies/validation/population
bash "$s/sample_replay.sh" ../TEvoX-validation/sample check-sample
```

原始归档的提取命令为
`python3 -B "$s/sample_audit.py" extract ../scratch/a22/TEvoX-validation ../scratch/a22/raw sample-new`，
随后执行 `python3 -B "$s/sample_audit.py" audit sample-new sample-new`。
其中 SRR15312079.json 来自 alpha.22 本地原始元数据，本轮已收入验证包。
