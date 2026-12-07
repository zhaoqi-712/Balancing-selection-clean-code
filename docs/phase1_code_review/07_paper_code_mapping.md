# 7. 论文方法 ↔ 代码对照（待补全）

**状态：还没有论文原文。** 我检索到的最相关论文是 Auxier et al. 2024, *MBE* 41(5): msae079，
“The Narrow Footprint of Ancient Balancing Selection Revealed by Heterokaryon Incompatibility Genes in *Aspergillus fumigatus*”
（[PMC11138114](https://pmc.ncbi.nlm.nih.gov/articles/PMC11138114/)）。它的方法是 BLAST 搜 het 基因 + MAFFT + vcftools 窗口 Tajima's D，
**不包含**本代码的“多组装比对深度扫描”，所以不是这套代码对应的论文。请提供论文 PDF（或服务器路径）后我补全下表。

在拿到原文前，下表用 `run_analysis.py` 中的方法注释作为“方法描述”。原文到手后会逐段替换，并把差异写进 `05_issues.md` 的 F 节。

| 方法步骤 | 方法描述（来源：`run_analysis.py` 注释） | 代码实现 | 一致？ |
|---|---|---|---|
| (1.1) 下载 | 下载参考基因组 + GFF，以及所有 assembly | `prepare_alignment.py:14,120`，NCBI `datasets` | ✅ |
| (1.2) 比对 | minimap2 asm5 | `prepare_alignment.py:270`，另有 `--secondary=no` | ✅（方法未提 `--secondary=no`） |
| (1.3) 注释 | AUGUSTUS 注释参考，保留 mRNA | `make_outputs.py:98`；保留的是 `transcript` | ⚠️ 措辞 |
| (2.1) 深度 | 逐碱基深度 | `bedtools genomecov -d` | ✅ |
| (2.2) 中等深度 | “intermediate-depth range” | `0.2N ≤ d ≤ 0.8N` | ✅（方法未给出数值） |
| (2.3) 合并 | 相邻或间隔 1–2 bp 合并；保留 >200 bp | `bedtools merge -d 2`；`end-start-1 > 200` | ⚠️ 差 1 bp |
| (2.4) 候选基因 | 与区域重叠 >100 bp | `≥100`；另有基因长度 >300、平均深度开区间 | ⚠️ 方法未提长度条件 |
| (3) 合并区域 | 相邻或隔一个基因 | rank 差 ≤2 | ✅ |
| (4.1-4.2) 分组 | 完整比对 = ref 型，其余 = 分化型 | 完整覆盖 + 比对长度 ≥90% | ⚠️ 90% 规则未写 |
| (4.3) 锚点 | 两侧 5 基因窗口中，选离候选区最远的基因作参考基因 | 每个 assembly 从最远基因起找第一个能比对上的；需同一 contig；距离差 <250%；上游窗口错位（B1） | ⚠️ |
| — | （未描述） | 侧翼平均深度 ≥0.2N；总数 ≥0.3N；每组 ≥0.1N | ❓ 需核对论文 |
| (4.4) 抽样 | 每组随机 7 个 | `random.sample`，无种子 | ✅（复现性问题） |
| (4.5) 可视化 | AUGUSTUS + clinker | `clinker -i 0.3` | ✅ |
| (5.1) 保守锚点 | 最近的保守参考基因 | identity ≥0.85，两组各 ≥60%，最多试 4 个 | ❓ 需核对论文 |
| (5.2-5.3) 注释 | 提取蛋白并注释、统计 | InterProScan Pfam + GO | ✅ |
| 验证 | （`a_validate_tool.py` 文档字符串）子抽样 10–300 个基因组 × 12 次，算灵敏度/FNR/FDR/FPR | 公式有误（B26） | ⚠️ |

原文中请特别帮我留意：深度阈值 20%/80% 的出处、物种与基因组数量、AUGUSTUS 训练集、对已知位点（MAT、het）的验证结果，这些阶段 2 都要用来判断结果是否合理。
