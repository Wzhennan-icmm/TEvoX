# 用真实果蝇组装追查独立 TE

**双排除后没有找到新的、能独立支持 yakuba–erecta 的 TE 插入。** 这轮可以复核一个既有外群空位点，敏感比对另找到一个外群候选。两者都在其他内群有占位，均不支持这两个物种独有的插入。对专门选出的 597 个候选，主要瓶颈出现在找到可靠的中间参考之前。未将候选计入树，也未将未确认来源的短缺失算作 TE。

## 既有 49 个位点的空位桥接

[预案](te_design.md)沿用 [alpha.11 的 49 个位点](../outgroups/te_validation.md)，已排除 DNAREP1_DM 和 TART_DV。yakuba 和 erecta 同时占位的只有三处。TEL018053 在五个内群均占位，TEL092361 还在 melanogaster 和 simulans 占位，TEL192001 还在 melanogaster 和 sechellia 占位。因此单靠补外群无法使它们成为目标分支独有的标记。

从既有内群空位记录提取 70 个连续序列模板，以原区间中点为中心各取左右 400 bp，另取距中点 500–5,000 bp 的两段远翼。对所有七个外群使用 [alpha.11 近远翼判据](../outgroups/te_design.md)。至少一个原注释占位来源的去 TE 拼接模板与一个真实空位模板都要跨接成功，近端两边界相差均不超过 25 bp，各自左右远翼通过。用模板间正反向全局编辑距离判断相对方向，差值不足全长 5% 时拒绝联合。可信竞争、冲突和与既有记录不符均可否决。只有 ananassae 有可用于此处额外排查的同等合并 BED。模板数不计入独立外群数。

49 × 7 个组合中，14 个有真实空位模板通过，其中 1 个同时有原注释占位来源支持。随后按[补查规则](te_follow_design.md)对全部 14 个组合用全基因组 BLASTN 复核占位来源近翼，沿用同一远翼与空位模板，2 个通过，12 个缺少过关的占位来源。坐标为 0 起算的切点，取支持模板中位数，偶数取较小值。

| 位点 | 外群 | 切点 | 证据与限制 |
|---|---|---|---|
| TEL192001 · TRANSIB2 | biarmipes | CM046025.1，27,662,607 | dm6、droEre1 与 droSim1 空位模板一致。重现既有定位，加入新模板后中位数相差 8 bp。ficusphila 有保留片段的读数，suzukii 有来源冲突。 |
| TEL092361 · Baggins1 | eugracilis | JAECYE010002143.1，474,360 | 原比对只有未注释占位来源通过。BLASTN 补出原注释 droEre1，另有 dm6 和 droSim1，和 droSec1 空位模板的 474,342 相差 18 bp。只有一个外群，限诊断。 |

TEL127411 在五个外群有 droEre1 空位模板通过，均缺少通过的原注释占位来源。此例说明，空位模板能找到保守序列，但单凭这种匹配不能把切点与特定 TE 关联起来。以上补查属于同一批数据的敏感性分析，不是独立重复。

## 从原始图谱重新筛选目标分支

从 [alpha.8 全部筛查记录](../independent/extra_search.md)选出仅 yakuba 和 erecta 占位、其余状态未知的全部 597 处，117 处双注释、480 处单注释。按目标物种预选，不能用于无偏估算误报率或树支持度。

使用[两个物种、九个组装的 5,126 条 TE 参考](../references/library.md)。两个来源都要命中同一未被排除的参考，单段 BLASTN 命中须满足查询覆盖 ≥60%、一致性 ≥70%、E ≤ 1e-8，开启 DUST，字长 7。剔除家族别名或与既有排除对照强匹配的参考。对六组装中的两类排除拷贝另做 DUST 开关两轮检查，字长 11，每次最多保留 20 个目标。任一命中覆盖 ≥70%、一致性 ≥85%、E ≤ 1e-8 即否决整个位点。

| 首个未通过条件或保留类别 | 位点 |
|---|---:|
| 已排除的家族或名称变体 | 149 |
| 任一来源不足 60 bp 或复杂度低 | 77 |
| 命中排除拷贝 | 12 |
| 无共同合格参考 | 70 |
| 共同参考，单注释，仅作线索 | 232 |
| 共同参考，双注释 | 57 |

对 289 处分别测试 orena、santomea、teissieri，尝试以保留片段为中间参考。原始两个来源必须各自有完整构型、近翼和两侧远翼支持，坐标方向一致且无竞争。867 次检查中 594 次无通过来源，266 次竞争或冲突，7 次仅单来源通过，**双来源通过 0 次**。没有可继续投射到其他内群及七个外群的中间参考，未将未测试的外群填为空位。库中同一条参考可能来自相同组装，共同命中本身不能证明原位共享。

## 宿主邻域与新组装复查

在查看首个近缘种结果后追加[宿主侧翼复查](te_anchor_design.md)。使用原有 droYak2 对 droEre1 全基因组比对，复用建图输入，无法作为独立验证。全部 597 处都检查同一条主比对能否跨越两侧，并要求方向校正后两端各 100 bp 至少 70 个精确匹配，距端点 500–1,200 bp 两侧各至少 280 个精确匹配，且均落入对方对应窗口。

289 处中有 24 处通过，包含 22 处单注释和以下两处双注释。两者的 yakuba 坐标都来自未定位序列，邻域还存在其他重复片段。

| 位点 | 左远翼、左近翼、右近翼、右远翼精确匹配碱基数 | 未通过原因举例 |
|---|---|---|
| TEL122331 · Gypsy12_I | 600、95、82、598 | teissieri 远翼所在序列冲突。GCF_003286155.1 正向命中后反查右翼不唯一。 |
| TEL202030 · ROOA_I | 672、94、83、663 | santomea 存在竞争位置。四个新组装均无法唯一双向重定位。 |

用 tevox-remap 对全部 24 处在[四个新组装](../references/assemblies.tsv)各做一次同物种双向复查。yakuba 的 GCA_047112585.1、GCF_016746365.2 各 0/24 通过，erecta 的 GCA_047116545.1、GCF_003286155.1 各 8/24 通过。两处双注释均为 0/4。GCA_047116545.1 中 TEL003405、TEL088783、TEL096492、TEL181436 均落在 CM120428.1 的同一区间 [2487708, 2488301)，因此通过数也不能直接当作独立事件数。现有数据不能区分所有重复拷贝或组装差异，失败不代表生物学缺失。

## 重放

从仓库根目录运行。验证包的 `te/` 包含比对 PAF、模板坐标、方向表、筛查和逐来源记录、汇总及新版组装重定位审计。以下命令从 PAF 和保存的方向表重新评判空位与近缘种，从逐来源记录重放 BLASTN 补查决策，核对已保存的家族命中及各步计数。包内不含基因组或模板序列，离线检查不会重新执行 BLASTN、全基因组比对或组装重定位。

```bash
s=studies/validation/bridge
python3 -B "$s/te_test.py"
bash "$s/te_replay.sh" ../TEvoX-validation/te work/check
```

从原始数据重算时使用 Python 3.12、minimap2 2.30 和 BLAST+ 2.16.0，后两者加入 PATH。参考 [alpha.11](../outgroups/te_validation.md) 准备原始组装、合并 BED 及含 templates.fa 的原面板，参考[物种表](../references/polarity_inputs.tsv)补齐三个近缘种压缩 FASTA，按[物种库流程](../references/library.md)准备原库及历史对照。使用[原图谱](../orthology/README.md)的 EQX PAF 和对应版本的未筛选状态文件。输出目录应为新目录。

```bash
set -eu
d=work/te12
fly=work/fly
outer=work/polarity
merged=work/run/merged
orig=work/te/panel
dual=work/alpha10/TEvoX-validation/dual/combined
s=studies/validation/bridge
mkdir -p "$d"
python3 -B "$s/te_map.py" empty --dual "$dual" --fly "$fly" --outer "$outer" --output "$d/empty"
python3 -B "$s/te_assess.py" empty --dual "$dual" --original "$orig" --panel "$d/empty" --merged "$merged" --output "$d/joined"
python3 -B "$s/te_follow.py" --empty "$d/joined" --dual "$dual" --original "$orig" --merged "$merged" --fly "$fly" --outer "$outer" --output "$d/follow"
python3 -B "$s/te_family.py" --fly "$fly" --merged "$merged" --controls work/library/results/hits.tsv --library work/library --screens work/alpha8/TEvoX-validation/extra-search/screens.tsv --states work/alpha7/TEvoX-validation/merged-strict/states.tsv.gz --output "$d/family"
python3 -B "$s/te_map.py" carriers --sites "$d/family/loci.tsv" --fly "$fly" --outer "$outer" --output "$d/carriers"
python3 -B "$s/te_assess.py" relatives --panel "$d/carriers" --family "$d/family/loci.tsv" --output "$d/relatives"
if [ "$(wc -l < "$d/relatives/sites.tsv")" -gt 1 ]; then
    python3 -B "$s/te_map.py" project --sites "$d/relatives/sites.tsv" --fly "$fly" --outer "$outer" --output "$d/project"
    python3 -B "$s/te_assess.py" project --sites "$d/relatives/sites.tsv" --family "$d/family/loci.tsv" --panel "$d/project" --merged "$merged" --output "$d/projected"
fi
python3 -B "$s/te_anchor.py" --loci "$d/family/loci.tsv" --paf "$fly/droYak2_droEre1.paf" --output "$d/anchor.tsv"
bash "$s/te_assemblies.sh" "$d" "$fly" work/genomes "$d/assembly"
python3 -B "$s/te_summary.py" "$d" "$d/summary.tsv"
```
