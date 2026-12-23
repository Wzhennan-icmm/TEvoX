# 既有 TE 的外群复核

## 主要结果

沿用 alpha.10 的 combined 面板，已剔除 DNAREP1_DM 和 TART_DV。49 个位点共有 107 条内群占位记录，84 条来自原注释。全部有可提取的近翼，105 条有两侧完整远翼。按[预设规则](te_design.md)对七个外群逐一比对，49 × 7 共 343 个组合中只有 3 个通过双来源核查。其余 340 个保持未知，含一处明确冲突。

| 位点与原有家族 | 外群 | 构型 | 外群坐标，0 起右开 | 支持来源 |
|---|---|---|---|---|
| TEL081711 · DM1731_LTR | ananassae | J | scaffold_13340，5,302,990 | dm6、droSec1、droSim1 |
| TEL081711 · DM1731_LTR | takahashii | F | CM058220.1，11,167,819–11,167,884 | dm6、droSec1、droSim1 |
| TEL192001 · TRANSIB2 | biarmipes | J | CM046025.1，27,662,599 | dm6、droEre1 |

J 表示去掉内群 TE 后的两翼在外群有跨接支持。F 表示外群原位保留与内群片段相似的序列，**家族标签只来自内群**。短片段同源可能来自保守宿主序列，不能据此给外群增加 TE 注释。对于仅允许获得事件的推断，F 可用于否决极性，没有独立家族确认时不能支持获得。上述三格均仅有一个模板来自原注释，要求两个注释来源时无通过者。

* TEL081711 在两个外群出现相反构型，不宜给出单一祖先状态。原来 ananassae 的近接区间为 5,302,987–5,302,990，本次切点与之相合。
* TEL192001 在 suzukii 由不同模板分别推得 F 和 J，已否决。biarmipes 的两个来源切点相差 8 bp，表中取较小中位数。只有一个外群支持 J。
* TEL018053 的原有 ananassae 接合没有被新方法独立确认。仅在调用集合 with_prior.tsv 中保留该历史读数。三处合计没有一处取得两个无冲突的独立外群组对 J 的共同支持。下述诊断结果不并入主表。

## 近端诊断

用 [alpha.9 的 BLASTN 规则](../references/polarity.md)替换近端比对，远端仍沿用同一批 minimap2 结果。因重复序列的全库搜索开销较大，原外群查全 49 处，另外六种仅做针对性复查。七外群的全 49 位点比较仅限于主面板。本次诊断沿用了相同的组装和远翼，证据不能累加计数。

* original/ 是 ananassae 的 49 处全查。加入两侧远翼后，重现 TEL081711 的接合。还在 TEL127411（PROTOP_B）得到一个新读数，原注释的 droSec1、droSim1 均跨接至 scaffold_13335 的 423,774，四个远翼通过。两次近端匹配均有 12 个边缘缺口列，恰为允许上限。该位点仅 simulans 和 sechellia 携带已知插入，未补强 yakuba 和 erecta。TEL043023 有竞争位置，拒绝定位。
* diagnostic/ 是主面板有调用、原有空位或来源冲突的三个区间 TEL018053、TEL081711、TEL192001，七外群均查。三个主调用在近端更换比对器后均重现，位置一致。另在 ficusphila、suzukii、biarmipes 的 TEL018053 有 F，与历史 ananassae 接合不同。保守片段的 TE 身份仍需独立核验。
* follow/ 将 original/ 相对历史记录新取得的 TEL127411 读数在其他六个外群复查。没有第二个外群通过。目标范围按上一步结果选取，不能将其作为额外随机测试。

## 判定细节与文件

两翼各取 400 bp，既查询原序列，也查询两翼直接拼接后的序列。每侧再取离边缘 500 至 5,000 bp 的远翼，单独检查方向、顺序、唯一定位和距离。原切点附近没有信息时保持未知。至少两个不同占位内群基因组在近端和两侧远端均须通过，其中至少一个原注释来源。其余来源若有合格但相反的近端读数或明确远端冲突，也会否决。技术门槛见 [te_design.md](te_design.md)。外群 droAna2 另检查合并 BED 与切点相邻碱基或保留片段的重叠。其他外群缺少同等注释，未能执行此项排查。

* sources.tsv 列出每个来源的近翼、左右远翼检查结果及失败原因。方向以各模板本身为准。calls.tsv 的 strand 对应 sources 字段第一条已通过模板。
* audit.tsv 记录每格结论，包括历史接合、未通过和冲突。summary.tsv 的 conflicts 是 missing 的子集。calls.tsv 只列通过的全新核查结果，其中可能包含对历史读数的重现。strong.tsv 仅包含至少两个原注释来源的结果。
* panel/inputs.tsv 给出本轮模板、输入证据、内外群组装的校验值。droAna2.bed 的 SHA-256 为 `a2909d78a9168bcacee6ccf9918baa9bb46b57346efc1f99b4a0d8e92399df8d`。验证包不含原始序列。

## 重放

从仓库根目录运行，使用 Python 3.12、minimap2 2.30-r1287、BLAST+ 2.16.0，并把两个外部工具加入 PATH。参照 [alpha.10 说明](../ancient/README.md)准备六个原始组装、合并 BED 和另外六个外群。dual 指向 alpha.10 验证包原 combined 目录。输出目录应为新目录。

```bash
set -eu
s=studies/validation/outgroups
fly=work/fly
outer=work/polarity
dual=work/alpha10/TEvoX-validation/dual/combined
bed=work/run/merged/droAna2.bed
t=work/te
python3 -B "$s/te_test.py"
python3 -B "$s/te_panel.py" --fly "$fly" --outer "$outer" --dual "$dual" --output "$t/panel"

score_te_panel() {
    python3 -B "$s/te_score.py" --panel "$t/panel" --dual "$dual" --bed "$bed" "$@"
}
blast_te_panel() {
    python3 -B "$s/te_blast.py" --panel "$t/panel" --fly "$fly" --outer "$outer" "$@"
}

score_te_panel --output "$t"
blast_te_panel --target droAna2 --output "$t/near"
score_te_panel --target droAna2 --blast "$t/near" --output "$t/original"
blast_te_panel --audit "$t/audit.tsv" --output "$t/verify"
score_te_panel --blast "$t/verify" --output "$t/diagnostic"
set -- --target eugracilis --target takahashii --target ficusphila \
       --target suzukii --target biarmipes --target elegans
blast_te_panel --follow-up "$t/original/audit.tsv" --output "$t/extra" "$@"
score_te_panel --blast "$t/extra" --output "$t/follow" "$@"
```
