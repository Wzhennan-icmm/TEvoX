# 双向编码诊断与后续 48 基因留出试验

执行前约定的第二轮规则为固定种子 21918317，排除首轮 48 个基因，其余纳入、截取、测量与评价依 [首轮预设](spike_design.md)。两轮序列搜索均使用全部两物种的转录本。覆盖任一命中至少 60 个配对 CDS 碱基的基因全部进入双向复核，使用 [真实测量](transcripts.md) 的原始最长 CDS 单段匹配及次优阈值。双向编码复核单独归档，不改动原始名称判定和实测指标。

## 复算

以 TEvoX 根目录为工作目录。first 为首轮加标归档目录，follow 为首轮额外双向 CDS 测量目录，hold 为留出试验归档目录。新结果目录须互不相同。以下命令分别重算双向 CDS 排序、原名称规则下的留出试验、留出试验的双向 CDS 排序。

```bash
s=studies/validation/structure
bash "$s/spike_pairs_replay.sh" "$follow" "$new_follow"
bash "$s/spike_replay.sh" "$hold" "$new_hold_baseline"
bash "$s/spike_pairs_replay.sh" "$hold" "$new_hold_pairs"
```

原始序列复测另需 [首轮加标](spike.md) 的相同环境和输入。base 为含 a9/genomes 的父目录，prior 为真实参考库转录本测量目录。follow 使用第一批未修改的命中。hold 从 8,371 个可选基因中抽样，并确认与首轮没有交集。排除只在抽样时发生，随后使用完整转录本集合。

```bash
python3 -B studies/validation/structure/spike_pairs.py follow "$base" "$first" "$new_follow_measurement"
python3 -B studies/validation/structure/spike_pairs.py hold "$base" "$prior" "$first" "$new_hold_measurement"
```

coding.paf.tsv.gz 为最长 CDS 匹配的归档特征。best.tsv 包含次优竞争，rbh.tsv 为互为最佳且达标的基因对，caution.tsv 为转录本风险。对每个物种，候选基因中的最长 CDS 与另一物种所有基因的最长 CDS 比较。次优来自全基因组，不能只在命中人工参考的基因中排名。每个方向要求同向、匹配 ≥120 bp、双方覆盖均 ≥70%、一致率 ≥75%，且另一基因的次优匹配数严格低于最佳的 90%。前后两批分别有 52/50、51/46 个 yakuba/erecta 候选基因，均保留 46 对。分别有 44/48、45/48 个抽中的基因进入互为最佳的集合。每批的候选可能包含未抽中但也能比对到人工参考的基因，因此基因对数量不能直接作为加标召回。

## 留出试验的原名称规则结果

未加双向支持时，38/48 个拼接阳性触发屏蔽，均由正确的 yakuba 基因提供支持，其中 37 个覆盖至少一半。命中真值 25,056/33,868 bp。8 条阳性参考的翼各误屏蔽 1 bp，共 8/19,200。单外显子对照误屏蔽 0/48、0/50,996 bp，全随机对照误屏蔽 0/48、0/53,068 bp。两个试验仅保证不同的基因 ID，同一家族的不同基因可能同时出现。留出集仍属于相同注释和人工构造分布。
