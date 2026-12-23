# ananassae 敏感比对诊断

已知双种子结果后，按[补充预案](sensitive-design.md)仅测试一种 k10 方案。对 1,733 处短插缺和 17 处长插缺，沿用同一批 7,781 条内群查询、droAna2 组装、合并 TE 注释两侧 20 bp 屏蔽和默认远翼要求。回比仍要求至少两个来源各有一对相容的远侧窗口，且无明确冲突。J 代表接合构型，F 代表长构型。这些位点的 TE 来源没有确认。

k10 方案同时改变了种子、窗口、比对打分和候选保留上限。变化反映整套参数的作用，不能归因于单独缩短种子。两组数据来自相同基因组，回比支持定位的邻域，不检验等位状态的真值。本诊断不并入联合树。

## 比较结果

两套方案在短插缺中各有 **10 处获回比支持**，其中 5 处重叠。17 处长插缺均未通过正向筛选。下表括号内依次为 J 和 F 数量。

| 方案 | 远翼通过 | 回比支持 | 回比冲突 | 回比未决 |
|---|---:|---:|---:|---:|
| 双种子 k15 + k11 | 16（6、10） | 10（3、7） | 3（2、1） | 3（1、2） |
| 单种子 k10 | 21（8、13） | 10（4、6） | 10（4、6） | 1（0、1） |

* [逐位点表](sensitive.tsv)中两组共有的 10 处远翼定位，状态、方向、所在序列名称及两端坐标完全一致。S143276 与 S175047 的正向支持来源都从 2 个增加到 5 个，前者的回比由未决变为支持，后者由未决变为冲突。
* k10 新增 11 处远翼定位（4 J、7 F）。仅 S136292、S140761、S176429 三个 J 与 S058040 一个 F 通过回比，其余 6 处冲突、1 处未决。
* k10 流失 6 处远翼定位（2 J、4 F），其中 5 处原有回比支持。3 处缺少有效跨界，2 处构型不确定，1 处仅有单一来源。

新增回比支持与流失相抵，冲突增多。该结果不足以支持将 k10 改为默认参数。

## 重放

在仓库根目录使用 minimap2 2.30-r1287。先按[定位说明](locate.md)准备旧版验证包、果蝇组装及合并 BED，并完成双种子远翼和反向核验。基线的反向核验覆盖本地调用全集，比较时按位点取远翼子集。旧版验证包不含查询序列，以下命令会在新工作目录中重新提取。

```bash
set -eu
s=studies/validation/outgroups
v=work/alpha10/TEvoX-validation
fly=work/fly
w=work/alpha11
i="$w/k10-input"
mkdir "$i" "$i/panel"
for name in short indels; do
    mkdir "$i/$name"
    cp "$v/$name/calls.tsv" "$i/$name/"
done
python3 -B studies/validation/ancient/crossings.py extract "$fly" "$i/panel" \
    "$i/indels/calls.tsv" "$i/short/calls.tsv"
bash "$s/sensitive.sh" "$i" "$fly" work/run/merged/droAna2.bed "$w/sensitive"
python3 -B "$s/sensitive_compare.py" "$w" "$w/sensitive" > "$w/sensitive/comparison.tsv"
cmp "$w/sensitive/comparison.tsv" "$s/sensitive.tsv"
```

原始查询 FASTA 的 SHA-256 为 `6041efebcf3ba162fa4dd0e54f0ca4298360807a73a57f05d0055cb6e614c0de`。
