# 原始长读段与果蝇组装的对应关系

先按组装报告里的 BioSample 和 BioProject 核对材料，再核对物种和品系。验证包中 `runs/longruns.tsv` 是可用数据目录，包含 ENA 文件地址、记录数、总碱基数、压缩字节数和 MD5。**列入目录不等于已取得完整读段，也不等于有读段跨过目标断点。** 每个断点的证据只使用实际测量结果。

| 组装 | 品系或分离株 | 组装 BioSample | 对应的长读段 |
|---|---|---|---|
| *D. yakuba* GCF_016746365.2 | Tai18E2 | SAMN15573791 | [SRR12277927](https://www.ebi.ac.uk/ena/browser/view/SRR12277927)，PacBio RS II |
| *D. erecta* GCF_003286155.1 | 14021-0224.00,06,07 | SAMN09383010 | [SRR10523778](https://www.ebi.ac.uk/ena/browser/view/SRR10523778) 至 [SRR10523782](https://www.ebi.ac.uk/ena/browser/view/SRR10523782)，共 5 个 Sequel 运行 |
| *D. santomea* GCA_016746245.2 | STO CAGO 1482 | SAMN15573959 | [SRR12282725](https://www.ebi.ac.uk/ena/browser/view/SRR12282725)，PacBio RS II |
| *D. yakuba* GCA_047112585.1 | 14021-0261.01 | SAMN16729707 | 此样本的 ENA 查询只返回表头。另有两个分离株名相同的 ONT 运行 |
| *D. erecta* GCA_047116545.1 | 14021-0224.01 | SAMN16729697 | [SRR13070599](https://www.ebi.ac.uk/ena/browser/view/SRR13070599)，MinION，同样本但不同项目 |

前 3 行的 7 个运行与组装同时匹配样本及项目，记为 SAMPLE_PROJECT。ENA 公布的压缩文件合计 58,634,792,261 字节。*D. erecta* 的 DereRS2 是混样，不能将五次运行当作五个独立个体。*D. santomea* 使用历史 GenBank 组装，报告称其与 RefSeq 序列有区别，坐标不能直接互换。

后两份 GCA 组装的报告均仅列 Illumina，另一个项目中的 MinION 同样本运行记为 SAMPLE_ONLY。目录还列出 9 个品系或分离株名相同但 BioSample 不同的长读段运行，记为 STRAIN_ONLY。例如 PRJNA751209 中另有 4 个 Tai18E2 运行，每个 163,482 条记录，恰为 SRR12277927 记录数的 1/16。尚无依据判定其与首个项目的读段是否重复，禁止直接相加作为独立分子数。

## 核对方法和限制

- `runs/assemblies.tsv` 列出五个 NCBI 组装统计报告的地址与摘要。五个报告均核对了原组装目录的 md5checksums.txt。这里的 stats_md5 只验证报告文件。组装序列必须另行核对。
- `runs/sources.tsv` 给出对应 ENA 请求。以 BioSample 命名的 TSV 保留原查询结果，包括短读段和无结果的表头。以 tax 命名的 TSV 是同物种 WGS 的 PacBio 和 ONT 候选。样本与物种表共有的运行号已逐项核对平台、体量、文件地址及校验值。先用样本号与项目号关联，其次用同样本不同项目，最后仅在同一物种内精确比较品系或分离株名。数据库后续增补会改变重新查询的结果。
- 访问 fastq_ftp 时在前面加上 `https://`。抽查 SRR12277927 和 SRR10523778 的前 4,096 压缩字节，均收到 HTTP 206，内容范围和整文件长度相符。短请求一度出现 503，下载时应逐块检查实际收到的范围。只读文件前缀无法验证 ENA 的整文件 MD5。抽样不支持用零命中排除插入。
- 抽查的 PacBio FASTQ 标题只有 SRR 记录标识及简短后缀，没有明确的 ZMW 孔号。一个分子可能产生多个 subread，不能自动将不同序号计为不同分子。比对端点去重是近似处理。样本内不同读段、同物种不同组装、不同物种的插入事件应分层记录。
