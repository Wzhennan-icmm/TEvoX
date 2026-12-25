# 果蝇案例 · 从群体断点到短型 TE 与 Pao 的嵌套史

适用版本 [TEvoX v0.5.0-alpha.23](https://github.com/Wzhennan-icmm/TEvoX/releases/tag/v0.5.0-alpha.23) · [完整研究记录](https://github.com/Wzhennan-icmm/TEvoX/blob/v0.5.0-alpha.23/docs/POPULATION.zh-CN.md) · [七个位点汇总表](https://github.com/Wzhennan-icmm/TEvoX/releases/download/v0.5.0-alpha.23/TEvoX-0.5.0-alpha.23-focus.tsv)

同一份 *Drosophila yakuba* 混池中，S033455 和 F0024 都有三个短型分子代表。为什么只有前者可以报告长短型共存？如果短型重复位于另一个转座元件 Pao 内部，怎样判断谁先插入？

本例把两项判断分开。先用原始分子检查宿主位置和断点，再用独立宿主背景比较拷贝历史。最后检验这些证据能否用于物种树。

## 1. 先分清样本和测序批次

| 材料 | 本轮使用的数据 | 用途 |
| --- | --- | --- |
| [SAMN15573791](https://www.ncbi.nlm.nih.gov/biosample/SAMN15573791)，约 600 只雌蝇混池 | 2017 年 PacBio SRR12277927 前 653,928 个记录 | 同一分子跨过两个切点 |
| 同一混池 | Illumina [SRR12340897](https://www.ncbi.nlm.nih.gov/sra/SRR12340897) 全部 29,514,572 对读段 | 另一平台检查局部接头 |
| [SAMN20511701](https://www.ncbi.nlm.nih.gov/biosample/SAMN20511701)，另一次取样 | 2016 年 PacBio SRR15312079、SRR15323435、SRR15323436、SRR15323437 共 653,928 个记录 | 检查另一份样本是否复现 |

两份样本和三套组装均关联 Tai18E2 品系。四次采集属于同一份样本。测序方向、平台和组装数均不能代替独立生物样本数。数据经过定向筛查，不能用代表数估算自然群体频率或判断个体杂合。详见[样本来源审计](https://github.com/Wzhennan-icmm/TEvoX/blob/v0.5.0-alpha.23/studies/validation/population/sample.md)。

## 2. 判断两种长度是否来自同一位置

长型表示含有目标核心的跨度，短型表示接近保留一份靶位重复的接头。短型本身不能判定祖先状态。以 GCF_016746365.2 的 NC_052530.2 为参考，坐标为从零起算的碱基间切点。

| 位置 | 两个切点 | 原混池 PacBio 长 / 短 | 第二份 PacBio 长 / 短 | 原混池 Illumina 左长 / 右长 / 短 |
| --- | --- | ---: | ---: | ---: |
| S033455（F0023） | 5916728 与 5916942 | 9 / 3 | 0 / 15 | 5 / 3 / 3 |
| F0024 | 9342192 与 9342392 | 3 / 3 | 0 / 17 | 2 / 2 / 4 |

PacBio 按去重后的分子代表计数，Illumina 按接头的不同起点计数。零表示本次没有检出合格记录。两个 Illumina 长型接头可能来自不同分子。

`tevox-mixture` 要求同一条长读段跨过两端，每侧至少有两个不重叠、与读段完全匹配且在全组装双链唯一的 21-mer。同分子和两端坐标都相距不超过 20 bp 的重复记录合并，去掉长度或方向冲突的组。每种长度至少三个代表且正反方向均有支持，才报告样本内混合。

- **S033455 达到 MIXED_SPANS。** 长型 4 正 5 反，短型 2 正 1 反。三条短型的主缺口均为 214 bp，含 212 bp 核心和一份 2 bp 重复，滑移一位后接头等价。向两侧延伸到 8 kb 后，独立宿主锚支持同位定位。对 droYak2 和 GCA_047112585.1 两套参考重新比对，原混池 12/12 和第二份样本 15/15 的长度判定均保留。
- **F0024 保持 REVIEW。** 六条代表全部正向，短型中仅一条缺口精确等价。旧组装中左翼延伸至 32 kb 仍有竞争位置。第二份样本确认短型，尚不能排除长型来自另一拷贝。

### 做一次敏感性分析

把每侧唯一宿主词由两个提高到三个，S033455 剩下 7 长、2 短，判定降为 REVIEW。原混池的短型数恰好达到默认门槛。第二份样本仅复现短型，尚未在第二份材料中复现两种长度共存。

## 3. 区分物理嵌套和祖先先后

在 F0014，NC_052529.2 上的 Pao 区间为 `[24703259, 24711246)`，两端 LTR 分别为 294 和 292 bp。内部核心为 `[24710066, 24710278)`。外层有 5 bp 靶位重复，内层有 2 bp 靶位重复。第二份样本有两条长读段跨过整个 7,987 bp 的 Pao 并接上外侧宿主锚，两条均为正向。

在 17 种果蝇的 22 份组装中，合并同位宿主后得到 14 个 Pao 同源背景，仅 F0014 携带短核心。遮蔽重复并核对外锚后有 7 个背景通过定位，进一步排除竞争后保留 4 个。删除短核心和对应靶位再建无根拷贝树，避免用待解释的性状决定拷贝关系。

| 比较范围 | F0014 的同组拷贝 | 分割重现次数 |
| --- | --- | ---: |
| 全段 | S02 | 308/500 |
| 右近端 | S02 | 473/500 |
| 远端 | P18 | 442/500 |

近端与远端给出不同近邻。两个 LTR 的标准化编辑距离是 10.20%，短核心与 11 个区块代表的中位距离为 1.42%。结果与 Pao 先插入、短核心后来嵌入相容，但两类序列不能共用同一分子钟。若根位于 F0014 的末端边，一次获得或一次丢失都能解释观测。**物理嵌套有支持，祖先方向未定。** 详见[拷贝树和外锚筛选](https://github.com/Wzhennan-icmm/TEvoX/blob/v0.5.0-alpha.23/studies/validation/population/pao.md)。

## 4. 什么可以进入物种树

S032538 在第二份样本的 10 个原始记录中出现额外 793–1,029 bp 的重复。来源家族未定，维持复杂结构未决。S033455 和 F0022 相距不足 50 kb，不能增加独立区块数。

排除 DNAREP1_DM、TART_DV 及其已知别名后，本轮新增符合要求的 *D. yakuba* 与 *D. erecta* 共享 TE 插入为 **0**。已有 17 个独立插缺区块单独作为对照。上述长短型和拷贝树不会自动写入物种树。

## 5. 在本地复算

在 Linux 下使用 Bash、Python 3.9+、unzip、gzip、cmp 和 sha256sum。从[版本附件](https://github.com/Wzhennan-icmm/TEvoX/releases/tag/v0.5.0-alpha.23) 下载以 `-source.zip` 和 `-validation.zip` 结尾的两个文件及 `-SHA256SUMS`。在同一新目录中执行以下命令。

```bash
set -e
v=TEvoX-0.5.0-alpha.23
grep -E '(source|validation)\.zip$' "$v-SHA256SUMS" | sha256sum -c -
unzip -q "$v-source.zip"
unzip -q "$v-validation.zip"
cd "$v"
s=studies/validation/population
bash "$s/replay.sh" ../TEvoX-validation replay23
cut -f1,2,3,6,14 replay23/batch/counts.tsv | grep -E '^(id|F0023|F0024)'
```

要复查提高门槛的影响，接着运行以下命令。两个输出目录都需事先不存在。

```bash
r=../TEvoX-validation/reads
for n in 2 3; do
  python3 -B scripts/tevox_mixture.py --targets "$r/targets.tsv" \
    --samples "$r/samples.tsv" --anchors "$r/anchors.tsv" \
    --alignments "$r/map.tsv.gz" --min-words "$n" --output "host$n"
  cut -f1,3,6,14 "host$n/counts.tsv" | grep -E '^(id|F0023|F0024)'
done
```

离线复算使用归档比对特征和测量表，验证包不含完整原始基因组和测序数据。重新下载读段、建立宿主索引和比对的方法见[命令与数据说明](https://github.com/Wzhennan-icmm/TEvoX/blob/v0.5.0-alpha.23/studies/validation/population/README.md)。
