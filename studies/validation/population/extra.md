# S032538 内部的额外重复

**SAMN20511701 的读段在 212 bp 核心内部还有一段重复，来源家族未定。** 该观察是检查原始长度冲突后追加的，不能用作独立的系统发生性状。以下坐标按组装正链，从零开始，右端不含。

## 同一位置与旁系同源区

- 取 batch/observations.tsv 的 F0019 和 SAMN20511701，四个运行共 10 个 spot，14 条比对。GCF NC_052530.2 的核心为 [2949036,2949248)。每条比对在 2949155 上下 20 bp 内均有一个 ≥500 bp 的插入操作。实际切点 2949152–2949159，长度 793–1,029 bp。同一 spot 只取全比对匹配数最多的一条，按 MAPQ 和跨度破除平局。按组装方向定向 10 条片段，45 对全局单位编辑距离除以较长长度后中位数为 20.42%。原始读段噪声及长度差都影响这个比例。未生成共识序列。
- GCF 切点两侧各 1,200 bp 与 droYak2 chr3R [788415,789615) 和 [790227,791427) 均完全匹配。两臂之间的区间 A 长 612 bp，但 [789617,789627) 是连续 10 个 N。将原始 spot 单独回贴 droYak2 全组装。每条记录都能在主比对中跨过 A 及两侧各 300 bp，且在 789617 上下 20 bp 内另见 171–203 bp 插入操作。这里每个 spot 独立选本次比对中匹配数最多的通过记录，可能不同于 GCF 的那次通过。部分读段另有显著插缺、分段或其他染色体比对。残余长度不能用来填补组装缺口。
- 邻近的区间 B 为 chr3R [796798,797575)，位于与上游重复臂同源的位置。A 与 B 的最佳同向局部比对有 581/601 个匹配，A 本身有约 126 bp 交错重复。在 chr3R [779000,809000) 内，9/10 条额外片段的最长局部比对落在 B 附近。10 条片段的整体编辑距离均更接近 B。B 无法替代 A 的宿主定位。A 与 B 的相似性为重复拷贝歧义提供了解释。
- 查询 alpha.20 净化库，包括其排除集。按单个 HSP 的查询覆盖长度统计，A 和 B 最高的排除命中均为 FBte0000312，分别覆盖 459 和 471 bp。alpha.15 的 mosaic/curated.tsv 将此标识对应到 Dmel 的 INE-1。10 条额外片段在未排除库中单次最多覆盖 215 bp，带 Pao 标签的单次命中最多覆盖 216 bp。相邻局部命中跨越多个参考标签，不能据此认定整段是 Pao、INE-1 或某个新家族。

## 复算

pass.tsv 中 qlo/qhi 沿定向后的整条读段。dro_hits.tsv 和 local.tsv.gz 的 BLAST 目标坐标为 1 起始闭区间，相对 chr3R 的 779000 起点。library.tsv.gz 和 reference.tsv.gz 分别对应原始额外段和组装 A、B。BLASTN 2.16.0 用 word size 8，关闭 dust，E ≤ 1e−8，至少 60 列。全组装回贴使用 minimap2 2.30 map-pb，要求主比对 MAPQ ≥30。测量表仅含摘要、哈希、命中和 CIGAR。

```bash
s=studies/validation/population
bash "$s/extra_replay.sh" ../TEvoX-validation/extra check-extra
```

离线复算核对相邻 batch 的 spot 摘要，从记录跨度、距离与库标记复算两张表。原始测量另需前期库与组装，及高质量区间按 `运行号.查询ID.gz` 存为无标题的压缩文本，由主说明的 `retarget.py` 写入 `new-measurement/extra-input`。在新测量目录中，batch、extra-input 和 extra 为同级目录。

```bash
b=../scratch
d=new-measurement/extra
mkdir "$d"
python3 -B "$s/extra_live.py" "$b" "$d"
python3 -B "$s/extra_compare.py" "$b" "$d"
python3 -B "$s/extra_score.py" "$d" "$d"
```
