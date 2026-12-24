# Flank transfer design

Use only 15 nominated yakuba representatives in the two structural groups.
At the GCF query location extract 1,500 bp per arm. Search full, excised,
left-only, right-only against yakuba as a self control, two erecta assemblies,
dm6, droSim1 and droSec1. Require a single strong placement of each arm,
MAPQ at least 30, at least 500 paired bases and 75% identity. Require at
least 30 matched bases per 48 bp proximal segment with a mapped position
in the inner 5 bp; gap-extrapolate at most four bases. Arm placements must
agree in contig and direction. Require a full or excised single alignment
covering both anchors with projected endpoints within 8 bp of independent
arms. A candidate short state has oriented span within 8 bp of zero,
an uninterrupted 24 bp central excised alignment and no ambiguous bases
at the join. A retained state needs span within 10 bp of native length and
a full alignment with at least 80% of query positions identical in the body.
Other cases remain uncertain. Count each target assembly separately and
never as an independent species replicate. These are provisional local
diagnostics, not calls of an ancestral state.

## 真实回查及复算

仅取两个中心 S002410（4 条，189 bp）与 S003580（11 条，196 bp）的成员，
核对 GCF_016746365.2 原始序列及两侧 120 bp。使用 minimap2 2.30，
PAF 及 source 均以 0 起始半开区间计，反向投影回原组装。四种查询来自同一
位置，不能算独立证据。覆盖定量使用独立双翼定位和单条跨接比对两道检查。
所有比对均需通过上述质量阈值。未达到端点标准时，仍列出唯一远锚之间的
长度 distal_span，及其相对于 yakuba 相同锚点间长度的差 delta_to_native。
该差值混合了整段内所有插缺，不能判为空位。未定位或定位多解都标为
NO_UNIQUE_ARMS。joins.tsv 仅记录通过连续性检查后需要核实模糊碱基的短型。

| 组装 | 双翼同序列同方向 | 仅远端 | 通过短型 | 通过保留型 |
| --- | ---: | ---: | ---: | ---: |
| yakuba 自对照 | 15 | 0 | 0 | 15 |
| erecta GCF_003286155.1 | 7 | 7 | 0 | 0 |
| erecta GCA_047116545.1 | 7 | 7 | 0 | 0 |
| dm6 | 7 | 7 | 0 | 0 |
| droSim1 | 5 | 5 | 0 | 0 |
| droSec1 | 7 | 7 | 0 | 0 |

两套 erecta 的 7 个配对位点一致，区间长度差逐一相同（缩短 155–527 bp）。
两中心分别缩短 157、155 bp，但左侧尚缺 470、303 bp。自对照只检查坐标
和计算链，不能估计跨物种灵敏度。上述结果未提供独立共享插入或精确空位。

另对 erecta 做全组装检索。copies_scan.cpp 要求双向有合格的精确 12-mer、
两侧各留 120 bp、全长无缺口相同率至少 80%。BLASTN 2.16.0+ 允许缺口且
不设两侧余量。两个组装均无合格无缺口命中，也无覆盖及同一性均至少 80%
的单条 BLAST HSP。两组最大单段覆盖为 88/189 和 91/196。两中心最强
命中重叠于 NW_020825198.1 的 19734080–19734170，在另一装配中为
CM120429.1 的 19745054–19745144（BLAST 按 1 起始闭区间）。同一短区
还反向命中另一端，不能叠加覆盖。该区不在这两个中心的远锚区间内。
分散的残片、序列高度变异、组装缺口仍可能造成漏检。

从已有原始组装与 seeds 输出重测，或仅给回放脚本提供非序列包和新的输出目录。

```bash
s=studies/validation/pangraph
base=../scratch
work=$base/a21/testsites
mkdir -p "$work/bundle"
c++ -O3 -std=c++17 "$s/copies_scan.cpp" -o "$work/scan"
python3 -B "$s/testsites_live.py" "$base" "$work" "$work/scan"
bash "$s/testsites_gapped.sh" "$base" "$work"
python3 -B "$s/testsites_score.py" "$work/bundle" "$work/bundle" "$base"
bash "$s/testsites_replay.sh" "$work/bundle" "$work/replayed"
```
