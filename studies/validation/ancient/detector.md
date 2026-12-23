# 短片段同源检测与果蝇复核

在两个携带者中分别查询同一条 TE 参考的相同区段，允许序列反向和带缺口比对。每个物种均须独立过线。程序提供复核线索，不把结果写入 TE 矩阵。已确认的家族、非局部拷贝、正交边界与空位点极性仍需另行验证。

## 果蝇实测

[预设方案](detector-design.md)使用原有的[九份物种特异性库](../references/library.md)，合计 5,126 条、6,007,990 bp。按参考名、亚家族别名及两种已剔除家族的历史注释对照强命中，标记 116 条有混淆风险的记录。它们全程参加搜索，任何一条通过双侧条件都会否决该位点。这仍无法识别所有未标注的别名。

* [134 对历史区间](detector-old.tsv)中，P03、C22、C103 过筛。此前 P03 与 C103 已有强命中，但比对均跨越候选边界。P03 没有通过双向定位的新组装。[250 对完整投影](detector-replicas.tsv)只重现 C22 和 C103。投影的 516 条序列中有 16 条缺少同组的另一物种。新旧组装可能来自同一材料，不能重复计数。
* C22 是本轮新增的复核线索。原 BLASTN 两个最长单 HSP 各覆盖约 58%，低于先前 60% 的要求。新方法匹配 Dyak.d15genomes.TE_00000247#Unknown 的同一区段。该参考未分类，两个物种分别有 1,097/1,158 和 1,102/1,163 bp 落入预测的 LManIV 编码区，均无 Gebert TE 注释重叠。[注释重叠](detector-overlaps.tsv)与[基因明细](detector-features.tsv)提示宿主基因同源可解释这一信号。尚不能确定独立 TE 来源。
* P09、P10 在两个新组装对中复现旧序列。前者位于 Mul1、后者位于 CG7878 的基因内，均无外显子或 Gebert TE 注释重叠。间隔种子筛查时 P09 没有共享的合格参考区段。P10 的最强共同区段只有 17 bp，得分 21.76 与 21.80 bits，长度、复杂度和得分均不足。
* 针对这两个位点，筛查后另做[无种子全库复核](detector-full.tsv)，不截取候选窗口。对每条参考分别计算两条链上的最优局部路径，仍按完整 134 对计算搜索规模惩罚。下表按 *D. yakuba*、*D. erecta* 顺序列出结果。共同段的比对虽比初筛更强，但各自最好的命中均低于 43.33 bits，查询跨度也不足。两个共同段对应不同的 LTR/Gypsy 参考记录，均不支持家族归属。

|位点|共同参考上的查询跨度（bp）|共同区段得分（bits）|不限制参考一致性的单物种最高分（bits）|
|---|---:|---:|---:|
|P09|17 / 15|22.08 / 22.30|24.80 / 25.80|
|P10|41 / 27|31.62 / 23.29|31.62 / 24.62|

对其他分析提示的 [TcMar-Tc1 参考](detector-tcmar.tsv)做探索性复查。P09 双方最强段在该参考的坐标为 [472,507) 与 [506,568)，仅重叠 1 bp，分别为 16.08 和 25.80 bits。P10 双方只共享 18 bp。两者均不足以支持该家族。

## 冻结模拟

取 192 条不同的未被标记、无 N 的真实库记录。截取 115、145、185、245 bp 片段，施加共同替换、一个单碱基缺失及一个单碱基插入，再对每个后代独立替换 3% 的碱基。第二个后代反向互补。以过筛集合中是否包含精确来源记录为成功条件。每格 48 对，具体分层见[逐对结果](detector-positive-calls.tsv)。

|共同替换概率|原 BLASTN 规则|新检测器|任一方法恢复|
|---|---:|---:|---:|
|20%|47|47|48|
|25%|34|44|46|
|30%|23|35|36|
|35%|4|19|19|
|合计|108/192|145/192|149/192|

新检测器单独恢复率为 75.52%，比原筛查的 56.25% 提高 19.27 个百分点。相对原筛查多恢复 41 对，漏掉 4 对，另有 2 对仅命中其他参考。两种办法的并集只用于度量可供复核的线索上限。模拟的真实来源就在受检库内，因此不能据此外推到未知家族，亦不能估计真实插入准确率或物种树支持率。

另取每个历史区间的 *D. yakuba* 序列，保留双核苷酸计数打乱四次，逐条与其反向互补序列配对。536 个背景对照中，两种方法均为 0 对过筛，详见[各组统计与输入指纹](detector-report.json)。默认间隔种子模式下，每对最佳共同段的较低一方得分中位数为 21.93 bits，最大为 33.10 bits。即使换用历史组较低的 43.33 bits 门槛，也没有通过者。P10 初筛 21.76 bits 处于该范围内。这个背景对照仅适用于默认搜索，不能直接比较无种子扫描得分。

另外取 48 条长记录分别截取两个不相交的末端。原筛查均能检出共享参考，新检测器无一通过。这里刻意选取同一记录的不同区段，用于检验是否误把共享记录当成共享部位，末端也可能真的含重复。

## 使用

需要 Python 3.8+ 与 C++17。普通运行从源码根目录执行以下命令。安装时可用 `make install-ancient`，然后直接调用 `tevox-ancient`，省略 `--scanner`。

```bash
make ancient-scan
python3 scripts/tevox_ancient.py --scanner build/tevox-ancient-scan \
  --queries queries.fa --pairs pairs.tsv --library library.fa \
  --exclude-refs excluded.txt --output screen.tsv
```

配对表为制表符分隔的三列，表头为 `locus_id`、`left_id`、`right_id`。后两列指向两个携带者各自的 FASTA ID，不能跨行复用。每个受检序列长 1 至 2,000 bp，限 ACGT，短于 40 bp 不能通过。参考可含 N。可选 `--exclude-refs` 每行一个精确参考 ID，须事先扩展别名。可选 `--exhaustive` 对每条参考逐链做完整局部动态规划，计算量随两端总碱基数的乘积增长，适合小批量复核。

坐标均为原始序列上的零起半开区间。`qstart/qend` 对应携带者，`rstart/rend` 对应参考。`overlap` 是两个参考区段交集除以较长跨度。`n_passing` 含所有达到双侧门槛的记录，包括触发否决的记录。输出每对一行，先报告否决，再报告合格线索，其余优先报告同区段结果。组内按较低一方的得分排序。

* `REVIEW` 需要复核。未标记的参考编号、TE 大类或多个库内记录均不代表已确认的独立家族。
* `EXCLUDED` 有过线参考位于排除列表。`NO_SHARED_HIT` 未找到共有参考。`DISCORDANT` 双方参考区段不一致。
* `WEAK`、`SHORT`、`LOW_COMPLEXITY` 依次检查分数、查询跨度、重叠三核苷酸的 Shannon 熵，仅显示第一个失败条件。

得分取局部最优路径相对查询一阶马尔可夫背景的对数似然比，单位为 bits。每条链每个参考只保留一个最优区段，可能漏掉次优同源段。阈值随库大小及本批所有受检序列的总长度变化，不宜拆小批次选择性报告。背景由查询本身拟合，该阈值是搜索规模惩罚，不能解读成经校准的显著性概率。未过线不能排除 TE 来源。

## 重放

先按 [alpha.9 步骤](../references/library.md)生成 `work/library` 下的 sources、results 和 gebert。测量使用 CPython 3.12.14 和 BLAST+ 2.16.0，固定随机种子 801624。使用全新输出路径。

```bash
make ancient-scan
s=studies/validation/ancient
d=work/library
out=work/detector
python3 "$s/detector.py" --sources "$d/sources" --results "$d/results" \
    --output "$out" --scanner build/tevox-ancient-scan
python3 "$s/detector_full.py" --results "$d/results" --detector "$out" \
    --scanner build/tevox-ancient-scan --output "$out/full.tsv"
python3 "$s/detector_full.py" --results "$d/results" --detector "$out" \
    --scanner build/tevox-ancient-scan --output "$out/tcmar.tsv" \
    --reference 'Dere.d15genomes.TE_00000511#DNA/TcMar-Tc1'
for table in overlaps features; do
    awk -F '\t' 'NR==1 || $1 ~ /^(P09|P10|P03|C22|C103)$/' \
        "$d/gebert/$table.tsv" > "$out/$table.tsv"
done
```
