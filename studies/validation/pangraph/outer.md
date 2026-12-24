# Pao 内部区和两侧的独立检索

探索性诊断，以 GCF_016746365.2 和 7400 bp 的
Dyak.droYak2.TE_00000499_INT#LTR/Pao 为限，采用 0 起始半开坐标。

按两个结构组向两侧各延伸 13 或 10 bp 排除保守反向互补区，依照
nested.tsv 的方向统一。分开比较 15 个位置各 1000 bp 左右外翼与
整个 Pao，BLASTN 词长 8，关闭 dust，E ≤ 0.001。30 条外翼均无
合格 HSP。连上中段后，最优 HSP 在左右分别最多延长 27 和 20 bp。
这 15 个位置都没有向远端持续匹配该 Pao 的证据。

另在同一装配以 minimap2 比较完整 Pao 与假定短型。短型从完整参考
中去掉 [676,890)，即共同段 [674,890) 内的 212 bp 和一份 2 bp
重复，保留左侧另一份。边界来自既有网格的探索，存在其他可能边界。
仅保留单条比对有至少 3000 个配对碱基、匹配占总列数至少 70%、
左右各 100 bp 至少 75 个匹配、最近各 12 bp 至少 8 个匹配且中央
连续无缺口和模糊碱基、保留重复完全一致的长同源区。长型还要求
中间 214 bp 连续且至少 90% 匹配。每个组装坐标只计一次。

- NC_052529.2 [24703553,24710954) 近全同长型，7395/7401 匹配，
  中央 214/214 匹配。
- 另有 5 个短型位置，分布在 4 条组装序列上。其中 3 个比对有
  5729–5888 个配对碱基，另 2 个有 3608–4093 个。5 个的 MAPQ
  均为 0，不能视作正交空位、完整 Pao 或独立事件。

结果与 Pao 参照携带嵌套短元件相容，仍可由内部多态或缺失解释。
其他位点缺少 Pao 外翼使单纯将其标为 Pao 碎片的依据减弱。
不能由共同的 2 bp 重复证明靶偏好、非自主性或插入方向。

## 重测与回放

```bash
s=studies/validation/pangraph
base=../scratch
out=$base/a21/outer
mkdir -p "$out/bundle"
awk '/^>/{keep=($1==">Dyak.droYak2.TE_00000499_INT#LTR/Pao")} keep' \
  "$base/a20/clean/library.fa" > "$out/paoref.fa"
bash "$s/outer_map.sh" "$base" "$out"
python3 -B "$s/outer_flanks.py" "$base" "$out"
python3 -B "$s/outer_score.py" "$out/bundle" "$out/bundle" "$base"
bash "$s/outer_replay.sh" "$out/bundle" "$out/replay"
```

回放使用保存的局部 HSP、全组装 CIGAR、测量区间和碱基质量统计，
不重新检索基因组。重新测量还需 testsites 和 seeds 的坐标表。
