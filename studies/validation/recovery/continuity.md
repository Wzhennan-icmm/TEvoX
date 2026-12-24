# 远缘连续宿主接头复核

`tevox-continuity` 利用已有外侧锚点给出的定向窗口，检查近缘短等位的接头在目标窗口中能否连续定位。候选位置由供体宿主序列决定，不用 TE 注释给切口打分。`LOCAL_REVIEW` 只供局部复核。升级为空位还需要全基因组独立回查、正交性和可靠的外群归组。序列缺失、弱臂、位置冲突均保留为未知。原有 `tevox-host` 不变。

## 接口与判据

从代码根目录运行。新扫描需要 C++17，离线复算仅需 Python 3.8+、Bash、diff、cmp。

```bash
make install-continuity PREFIX="$HOME/.local"
export PATH="$HOME/.local/bin:$PATH"
tevox-continuity --donors donor.tsv --windows windows.tsv --draws 999 --output host19
tevox-continuity --replay host19 --output check19
```

- 供体表头为 `locus_id species left right`，目标表头为 `locus_id target contig start strand sequence`，均使用制表符。每个位点提供 2–32 个不同供体物种，接头两边各至少 84 个已判定碱基。建议各 216 个。每个目标只能给一个定向窗口，长 168–20,000 bp，且不能用它自身作供体。负链序列须先反向互补，起点仍是组装上较低的零基坐标。不得出现模糊碱基。
- 对每个供体，在切点前后各取 72 bp，目标首端可自由截断，臂末端紧邻接头的 8 列不允许空隙。匹配 +2，错配 −2，长度 n 的空隙扣 5+n。搜索距目标窗口两端至少 60 bp 的所有切点。每个位置取各供体 L+R+min(L,R) 的第二高分，挑最高位置，平分时保留定向窗口靠左位置。候选及四分以内的包络边界都按基因组切口坐标报告，包含两个边界。
- 至少两个供体分别满足双臂各 ≥18 分、左右各 12 bp 中至少 6 个匹配、合计至少 14 个匹配。四分以内的位置跨度 ≤6，距峰值超过 6 bp 处的竞争者至少低 8 分。左右两臂各自按第二高分找到的独立峰相对共同切口的偏移均 ≤6，独立选点总增益 ≤10。将供体切点分别移动 ±12 bp 后检测到的变化误差 ≤4 bp。改用每个供体两侧共有的最长可用臂（至多 216 bp）后偏移 ≤6 bp。
- 另取拟合切点前后各 32 bp 的直接匹配数，仍用第二高供体值。每次将目标整块 6 bp 打乱，末尾余下的碱基不动，在可容纳 64 bp 的所有位置重新取最高直接匹配数。这是对直接匹配的保守搜索校正。含平分的超越次数加一，除以重排次数加一，再乘批内全部窗口数并截断到 1，要求 ≤0.05。默认 999 次重排仅能支持至多 50 个窗口，不应为取得显著性而拆小面板。最大 9,999 次。校正依赖局部块可交换假设，同源、组成异质性和重复结构都限制解释。供体之间也可能相关。
- `features.tsv` 存定向窗口偏移量、各分数、哈希和重排计数。`summary.tsv` 的 `candidate`、`low`、`high` 是原生组装坐标，或标为 window 的试验窗口坐标。输出显示首个未通过条件。两个尺度都很弱时，候选最高位置本身无可靠定位含义。

## MARINA 实测

沿用 alpha.18 近缘短对照推定的共同切点。三个短对照逐个回查均精确返回，两个已知长等位均未获通过。远缘九个组装仍为 0/9。biarmipes 与 suzukii 保留历史上相互投影的候选，但 72 bp 和 216 bp 臂的最优切口分别相差 164、172 bp。takahashii 两侧独立峰的最大偏移为 10 bp，72 和 216 bp 的切口相差 159 bp。三者在共同切口均无供体满足双臂最低分，不能记为空位。

MARINA 周围原有三个保守标记跨物种共 21 个可比较窗口，精确坐标由 18/21 增至 21/21，三处新增均来自同一个 dm6 窗口偏移 3750。插入 96 bp 后仍为 0/21。这三个标记参与开发，不能当独立验证。旧模拟 36 个接头由 32 个提升至 34 个，插入和完整重复共 72 个仍无误过。

## 新模拟留出集

通过初版规则冻结后运行。三名供体各独立变异 4%，目标以 25%、30%、35%、40% 分化，每组 12 个。每个目标的左右臂各在 42–95 bp 处再加入长度 1–3 bp 的小插缺。成对产生完整重复、54 bp 插入、接头处 24 bp 替换及不相关背景。详见 [预设方案](continuity-design.md)。

|目标分化|alpha.18 ±2 bp|新方法 ±2 bp|
|---|---:|---:|
|25%|10/12|12/12|
|30%|8/12|9/12|
|35%|6/12|8/12|
|40%|3/12|3/12|
|合计|27/48|32/48|

精确定位由 26 增至 32 个，±2 bp 标准下新增 6、失去 1 个。192 个负对照中的误提名由 1 降至 0，旧版唯一误过来自替换。各类对照共享模拟背景，样本量有限，无法据此断言误报率为零。40% 分化时两种方法都只找回四分之一。

## 独立区域的真实标记

在上述测量后又冻结了[跨染色体臂标记抽样方法](continuity-external.md)，沿用原算法与阈值。选取 dm6 的 chr2L、chr2R、chr3L、chr3R，排除 MARINA 前后各 500 kb，要求同臂标记间距至少 100 kb。依据 dm6 对 droSim1、droSec1、droAna2 全基因组 PAF 中的主比对，要求每个组装有一条通过质量门槛的长比对，至少两边各 300 bp 且中心 ±8 bp 没有空隙。以同次长比对 CIGAR 给出的 droAna2 坐标为代理真值。困难组在中心 72 列无空隙且仅 40–51 列匹配，普通组不设这条限制。每组每臂各 12 个，逐组比较相同 480 bp 目标窗口和相同数量的重排。

|组别|目标数|旧版提名|新版提名|旧版精确|新版精确|旧版 ±2 bp|新版 ±2 bp|
|---|---:|---:|---:|---:|---:|---:|---:|
|困难组|48|33|38|31|38|32|38|
|普通组|48|46|47|45|47|46|47|
|合计|96|79|85|76|85|78|85|

在每个目标位置插入邻近窗口外的 48 bp 后，两种方法均为 0/96 提名。各区域来自可建立长比对的连续片段，代理真值也使用同一批基因组。该测试说明有长比对锚点的局部切口可得到更高回收率，无法估计极端退化区的空位准确率。

## 复算与重测

从仓库根目录使用全新目录进行复算。离线材料不含原始序列。复算重新检查主特征并重做全部 17 组新判定和统计对照，旧版基准取自已保存的决策。

```bash
s=studies/validation/recovery
bash "$s/continuity_replay.sh" ../TEvoX-validation/continuity replay-host19
python3 -B tests/test_tevox_continuity.py
```

从头重测需保留 a17/split、a18/host 以及原始 fly 中 FASTA 和带 eqx CIGAR 的 dm6_dro*.paf。另需 BLAST+ 2.16 的 blastn。软件首次安装按上文命令，或编译本地扫描器。外部取样会将四套基因组读入内存。

```bash
s=studies/validation/recovery
b=../scratch
d=fresh-continuity
mkdir "$d"
make continuity-scan host-scan
python3 -B "$s/continuity_live.py" baseline "$d/base"
python3 -B "$s/continuity_live.py" live "$b/a17/split" "$b/a18/host" "$d/base" "$d/bundle"
python3 -B "$s/continuity_external.py" "$b/fly" "$d/remote"
python3 -B "$s/continuity_score.py" combine "$d/remote" "$d/bundle"
python3 -B "$s/continuity_score.py" score "$d/bundle" "$d/bundle"
```

`performance.tsv` 汇总各面板在两版中的提名、精确和 ±2 bp 数量。gained 与 lost 按是否提名统计，未引入真值位置。`comparisons.tsv` 逐例列出坐标、偏差与两个判定。`external.tsv` 保存四个组装上的切点与方向。为避免误用，插入等负对照不填连续切口真值。
