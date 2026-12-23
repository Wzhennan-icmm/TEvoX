# 物种特异性 TE 参考库与新组装注释复核

先查 14 个既有重点区间，再将其余 120 个区间作为补充筛查。两个物种的老组装提供 268 条候选序列。四个新组装提供通过双向定位的 516 条序列，其中重点区间为 52 条。多个组装可来自相同材料。序列数、参考记录数与独立插入事件数必须分别统计。

## 数据

- [van Lopik 等，2023](https://doi.org/10.1038/s41467-023-42787-1) 的 [Drosophila_TE_libraries](https://github.com/susbo/Drosophila_TE_libraries/tree/8aa3e769f085a03e9fcab894a56cf9252b0ac703) v0.99 采用各组装独立构建、半人工整理的重复序列共识库。D. yakuba 的五份含 3,383 条，D. erecta 的四份含 1,743 条，共 5,126 条、6,007,990 bp。包括 UCSC 历史组装、RefSeq、Kim 等和 Miller 等组装。参考名含原组装标识，避免把不同文件里的相同编号合并。所有 FASTA 均按 ID 对照对应 info 文件，核对类型与长度。保留未分类记录。库可能包含当前受检位点，匹配本身不足以确认独立插入。
- [Gebert 等，2025](https://doi.org/10.1186/s13059-025-03527-4) 的 [30_fly_genomes](https://github.com/d-gebert/30_fly_genomes/tree/6d31bb04dd04aaad7e2b9a74d26b475602a32fb6) 提供染色体级 TE、基因和串联重复注释。使用 GCA_047112585.1 与 GCA_047116545.1 的 X、2L、2R、3L、3R、4，依次对应 Muller A 至 F。逐染色体核查所有 RepeatMasker 记录推回的总长度，12 条一致。对每个可检查区间验证实际序列、方向及长度。RepeatMasker 和 GFF 的 1 起闭区间转换为 0 起半开，串联重复表按 0 起闭区间处理。按特征类型合并重叠碱基。
- [下载清单](library_files.tsv) 固定版本、文件大小、Git 对象标识及 SHA-256。重放时校验 SHA-256。原始库、组装和 BLAST 数据库需另行获取。库的 GPLv3 许可、Gebert 仓库的 MIT 许可及组装来源说明见各原始项目。

## 结果与限制

按[预设查询条件](library_design.md)，BLAST+ 2.16.0 采用 word size 7，初筛 E ≤ 0.001，强匹配要求同一 HSP 上 E ≤ 10⁻⁸、序列一致性至少 70%、查询覆盖至少 60%。主分析启用 DUST，关闭 DUST 的敏感性对照得到相同的两个强匹配候选。HSP 的查询跨度可含缺口。参考覆盖检查使用比对区间并集，不将重复 HSP 数当成拷贝数。

1. P03 的两份旧组装序列各 107 bp，完整匹配两个 *D. erecta* 的 LTR/Gypsy 参考，序列一致率为 99.065% 和 100%。在源组装加入左右各 5 kb 重新比对，跨过候选边界后，左右各延伸 66 至 559 bp。四个新组装均有一侧映射不唯一。两个参考可能覆盖同一较长重复片段，无法将原 107 bp 缺口单独计为插入。
2. P12 的 *D. erecta* 三个组装只获得长 25 bp 的局部命中，E 为 2.01×10⁻⁴，覆盖率 26.3%，*D. yakuba* 无对应命中。其余 12 个重点区间均无初筛命中。13 个通过新定位的重点区间在两份 Gebert 组装中均无 TE 或串联重复重叠。P04、P05 在双方均完全位于预测编码区，P01、P06 在双方也都完全位于外显子内。注释重叠只作为复核线索。
3. 另 120 个区间中，只有 C103 在双方强匹配同一 DNA/CMC-EnSpm 参考 rnd-5_family-8476，六份组装均重复出现。加上侧翼后，同一 HSP 在每边延伸 1,246 至 1,551 bp，覆盖约 3.1 kb。*D. yakuba* 中 249/308 bp 和 *D. erecta* 中 251/312 bp 位于预测编码区，两者都没有 Gebert TE 注释重叠。现有证据无法独立确认这一约 310 bp 边界。
4. 另将上述三份完整参考反查 alpha.8 六组装的 199,433 条历史注释本体。DUST 开，word size 9，E ≤ 10⁻⁸，按 BLAST 1 起闭区间报告。TE_00000550_INT 的 119 条命中都落在 912–1554，P03 命中 361–477。TE_00000110 的 112 条命中都落在 1–187，P03 命中 546–662。C103 的参考未匹配本体库。该检查仅说明这批已注释片段未覆盖对应的参考区段，不能判断整个参考的来源或排除 TE 归属。
5. 九条参考自身的 250 bp 片段均强匹配，28 条等组成打乱序列均无初筛命中。每物种每类随机抽取 50 条 80–262 bp 历史注释片段作为对照。启用 DUST 时，DNAREP1_DM、TART_DV、其他标签分别有 90/100、7/100、83/100 获得任意强命中。关闭后为 90、40、83。旧注释可能有误，命中也未必与原标签一致。缺少命中不能排除高度分化或低复杂度的重复。
6. 数据库的类型常只到大类，许多参考只有编号。名称筛查检索 DNAREP1、DINE-1、INE-1 和 TART 等字样。输出中 unflagged 仅表示参考名和亚家族标签未检出这些字样。另查上述 200 条已排除家族对照中强命中的参考，均未与 P03 或 C103 的强匹配参考重合。这不足以排除所有别名或远缘相似性。两个候选都未进入建树矩阵。

## 重放

从源码根目录执行，准备 alpha.7 的合并注释及旧组装、本轮四个组装及每个组装的双向投影目录。组装文件按下载的原始前缀改为 .fa 后缀。使用新输出目录和 PATH 中的 curl、makeblastdb、blastn。测量使用 CPython 3.12 与 BLAST+ 2.16.0。已缓存完整清单后可省略 `--download`。

```bash
set -euo pipefail
s=studies/validation/references
d=work/library
fly=work/fly
merged=work/run/merged
genomes=work/genomes
maps=work/maps
python3 -B "$s/library_project.py" --maps "$maps" --output "$d/projection"
python3 -B "$s/library.py" --sources "$d/sources" --download --fly "$fly" \
    --merged "$merged" --projected "$d/projection/projected.fa" --output "$d/results"
python3 -B "$s/library_gebert.py" --sources "$d/sources" --assemblies "$genomes" \
    --projections "$d/projection/projections.tsv" --projected "$d/projection/projected.fa" \
    --output "$d/gebert"
python3 -B "$s/library_context.py" --results "$d/results" --fly "$fly" \
    --assemblies "$genomes" --projections "$d/projection/projections.tsv" --output "$d/context.tsv"
python3 -B "$s/library_segments.py" --results "$d/results" --fly "$fly" \
    --merged "$merged" --output "$d/segments"
```

主要文件包括 results/loci.tsv（134 个区间）、results/hits.tsv（全部初筛比对）、gebert/overlaps.tsv（逐样本注释重叠）、context.tsv（扩展窗口）和 segments/support.tsv（参考区段复核）。汇总表中的 shared_relaxed_refs 和 shared_unflagged_strong_refs 先在每个物种内合并不同组装的命中，再取两物种的交集。是否在新组装中复现需查各查询的明细。
