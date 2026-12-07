# 7. 论文方法 ↔ 代码逐项对照

**论文**：Zhaoqi Leng, *Genome-wide depth-based identification of long-term balancing selection in fungi reveals its unexplored genomic features*，MSc thesis，Wageningen University，2026-01-19（`Thesis_Zhaoqi.pdf`，第 2 节 Materials & methods，第 9–13 页）。
**代码**：`BenAuxier/long_term_balancing` commit `f7ffb5a`（2026-02-05）。

**版本说明（已核实）**：论文日期之后，`run_analysis.py` 只在 `7a162f4`、`0269c63`、`f7ffb5a`（2026-01-22 至 02-05）三次提交中被修改，`git diff` 显示改动**全是注释和文档字符串**（外加删掉一行未使用的 `CDS_dict = False`）；其他主流程模块的最后修改都早于论文日期。所以当前代码的逻辑就是写论文时的逻辑。唯一的例外是 `a_validate_tool.py`，它在 2026-01-19 当天及之后还在改（见 7.3）。

图例：✅ 一致　⚠️ 有出入　❌ 不一致　➕ 代码有、论文没写　➖ 论文有、代码没有

## 7.1 主流程

| # | 论文原文（页码） | 代码实现 | 判定 |
|---|---|---|---|
| 1 | “implemented in Python (v3.13.7) and R (v4.4.1)”（p9） | `merge_region.py:207` 的 f-string 语法要求 Python ≥3.12，与 3.13.7 相符。R 代码（作图）**不在原仓库中** | ✅ / ➖ R 脚本缺失 |
| 2 | 参考基因组从 NCBI 下载，注释用 AUGUSTUS 重新预测（p9） | `download_reference_genome()` `prepare_alignment.py:120`；`prepare_augustus_reference()` `:304` | ✅ |
| 3 | 其他 assembly 从 NCBI 下载，质量从 contig 级到染色体级（p9） | `download_genomes()` `:14`，不检查组装级别 | ✅ |
| 4 | minimap2 `-ax asm5`，“allows 5% sequence divergence”（p9） | `prepare_alignment.py:270`：`-ax asm5 --secondary=no` | ✅ ➕ `--secondary=no` 未写 |
| 5 | 中等深度区间为输入 assembly 数的 20–80%（p10，图 1C） | `run_analysis.py:112-113`：`0.2N`、`0.8N`；`depth_calculation.py:101` 闭区间 | ✅ |
| 6 | 逐碱基深度用 `bedtools genomecov`（p10） | `depth_calculation.py:17` `genomecov -ibam -d` | ✅ |
| 7 | `bedtools merge -d`，允许相邻位点间最多 2 bp 的空隙（p10） | `depth_calculation.py:116`，`base_interval="2"`（`run_analysis.py:125`） | ✅ |
| 8 | 图 1C 标注区域按 “depth and length” 筛选，region 3/4 被排除 | `filter_region_length()` 保留长度 >200（实际 `end-start-1 > 200`，`depth_calculation.py:143`） | ➕ 正文没写 200 bp；⚠️ 差 1 bp |
| 9 | “at least 100 bp overlapping” 的基因为候选基因（p10） | `merge_region.py:66`：`included_bases < 100` 则排除，即 ≥100 | ✅ |
| 10 | （未写） | 候选基因长度 >300 bp（`merge_region.py:61`）；重叠碱基平均深度须在开区间 `(0.2N, 0.8N)`（`:70`） | ➕ |
| 11 | 相邻或只隔一个基因的候选基因合并为候选区域（p10，图 1D） | `merge_region.py:204` rank 差 ≤2 | ✅ |
| 12 | “candidate regions with a relatively low (< 20%) average alignment depth across the five upstream **or** downstream genes were excluded”（p10-11） | `analyze_position.py:323`：上游平均 ≥0.2N **或** 下游平均 ≥0.2N 就保留，即**两侧都低才排除** | ⚠️ 论文句子有两种读法：“任一侧低就排除”（更严）或“两侧都低才排除”（代码）。需要你确认本意 |
| 13 | （未写） | 侧翼平均深度除以固定的 5，而不是实际基因数（`analyze_position.py:321`） | ➕（问题 B5） |
| 14 | 检查每个 assembly 是否比对上 5 个上游、5 个下游位点（p11） | `find_position_seq()` 取窗口；**上游窗口错位一位**，包含候选区第一个基因、漏掉第 5 个上游基因（问题 B1，已验证） | ❌ 代码 bug |
| 15 | 用比对文件的 CIGAR 计算锚点在 assembly 中的坐标（p11） | `find_read_coordinate()` `analyze_position.py:103` | ✅ |
| 16 | “Among the successfully aligned … loci, the loci farthest from the candidate region were selected”（p11，图 2A） | `find_up_down_loci_one_status()` `:495-544`，从最远的基因开始找第一个比对上的 | ✅ |
| 17 | （未写）“比对上”的定义 | 比对必须完整覆盖该基因（`:58-60`），且在 assembly 上对应长度 ≥ 参考长度的 90%（`:86`） | ➕ |
| 18 | （未写） | 上下游锚点必须在同一条 contig 上（`:552-555`）；两锚点间距与参考相比差异 <250%（`:587`） | ➕ |
| 19 | （未写）ref/divergent 分组的定义 | 完整覆盖整个候选区（且 ≥90% 长度）的 assembly = ref 组，其余 = divergent 组（`:344-347`）。论文图 1B 的含义一致，但正文没有给出操作定义 | ➕ |
| 20 | 任一侧找不到参考基因的 assembly 被排除（p11） | `:549-550`，`continue` | ✅ |
| 21 | “candidate regions for which fewer than 30% of genome assemblies contained both upstream and downstream reference genes were excluded”（p11） | `:689`，`all_aligned_reads_number < 0.3N` | ✅ |
| 22 | （未写） | 两组都必须非空（`:682`），且每组 ≥ `0.3N/3 = 0.1N`（`:695`） | ➕ |
| 23 | “all extracted sequences were annotated using AUGUSTUS. **Subsequently**, seven … and seven … were randomly selected”（p11） | 先随机选 7+7（`make_outputs.py:215`），**只注释被选中的**（`:248`） | ⚠️ 顺序不同；对图的内容无影响（推测：AUGUSTUS 对每条序列独立预测，先后不影响结果），只是计算量更小 |
| 24 | 参考基因组的对应区域也被提取并加入可视化（p11） | `extract_reference_allele_augustus/_ref()` `:457,477`，AUGUSTUS 和 RefSeq 两套注释各一份 | ✅ ➕ RefSeq 那份正文没写 |
| 25 | clinker 可视化（p11）；图 3 注：identity <30% 的连线不显示（p14） | `visualization_clinker.py:54` `-i 0.3` | ✅ |
| 26 | 用 clinker 两两比较所有提取序列的基因来找保守侧翼基因（p11） | `run_clinker_data()` `-i 0.01` → `load_clinker_csv.py` | ✅ |
| 27 | “conserved if its homologs with **more than 80%** sequence identity were detected in **over 80%** of both the reference and divergent genome assemblies”（p11） | `high_threshold = 0.85`（`run_analysis.py:267`）；`ratio_threhold = 0.6`（`:271`）；判断为 `>= 0.85`、`>= 0.6`（`load_clinker_csv.py:145,197`） | ❌ **identity 85% vs 80%；比例 60% vs 80%** |
| 28 | “the closest conserved flanking genes”（p11，图 2E） | 从候选区边界向外**最多试 4 个**基因（`load_clinker_csv.py:185`） | ➕ 上限 4 未写 |
| 29 | “identified the upstream and downstream genes most similar to the reference flanking genes, requiring a minimum sequence identity of **30%**”（p12） | `basic_threshold = 0.4`（`run_analysis.py:268`），`count_similar_genes()` 用 `>= 0.4` | ❌ **30% vs 40%** |
| 30 | 两锚点之间的基因提取蛋白序列（p12，图 2F） | `find_intermediate()`、`extract_aminoacid()` `load_clinker_csv.py:215,314` | ✅（但有 B12 顺序问题） |
| 31 | “functional annotation … using InterPro with **PROSITE**”（p12） | `interproscan.sh … -appl Pfam`（`load_clinker_csv.py:461-462`），读取时只保留 `source == "Pfam"`（`:563-564`） | ❌ **PROSITE vs Pfam**。`git log -S'"Pfam"'` 显示 Pfam 从 2025-12-05 起就在代码里；`extract_domain_info()` 的变量名 `prosite_*`（`:801`）暗示曾经用过 PROSITE（推测） |
| 32 | 汇总每个候选区域在各基因组中的注释（p12） | `output_annotation_results()` → `interpro_annotation.xlsx` | ✅ |
| 33 | （未写） | 每组最多 15 个 assembly 进入 InterPro 分析（`run_analysis.py:109`），也是随机抽 | ➕ |

## 7.2 GO 富集（论文 2.3，p13）

| 论文 | 代码 | 判定 |
|---|---|---|
| 用 gffread 提取参考基因组全部蛋白，eggNOG-mapper 注释 GO，作为背景 | `go_annotation.py:99,117`：`gffread -y`、`emapper.py --cpu 8 --go_evidence all`；`find_background_genes()` `:193` | ✅（独立脚本，不在 `run_analysis.py` 中） |
| 测试集为候选基因的 reference idiomorph | `go_analysis/all_candidate_genes.txt`（`make_outputs.py:85-88`）= 与候选区域重叠的 RefSeq locus_tag | ✅ |
| GO 富集检验和作图用 R | **原仓库没有 R 代码** | ➖ |

## 7.3 性能评估（论文 2.2，p13；结果 3.2，p19-20）

| 论文 | 代码 | 判定 |
|---|---|---|
| A. flavus、A. fumigatus、F. oxysporum、S. cerevisiae；先用全部（>300）assembly 得“真集” | `a_validate_tool.py:520-521` 读 `…/{species}/statistics_data/all_candidate_genes.txt` 作真集 | ✅ |
| 子抽样 10, 15, 20, 30, 50, 75, 100, 150, 200, 300，各 12 次 | `:500-501`：`[10, 15, 20, 30, 50, 75, 100, 150, 200, 250, 300]`，`replication = 12` | ⚠️ 代码多一个 **250** |
| TN = “loci found in neither set” | `:407` `true_negative = gene_num - num_BS_genes`，即“全部基因 − 真集”，没有减去 FP | ❌ 与论文定义不符（问题 B26） |
| 计算 sensitivity、FNR、FDR、FPR，用 R 作图 | `:410-419`：FDR = `FP / num_BS_genes`，标准定义应为 `FP / (TP+FP)`；FPR 用了上面错误的 TN | ❌ / ❓ 论文图 11 可能是在 R 里从 TP/FP/FN 重新算的，也可能直接用了这里的列。**需要你找到 R 脚本确认**（推测） |
| 子抽样 | `sample_nonempty_lines(..., None)`（`:298`，`seed=None`），不可复现 | ➕ |
| （补充）该文件在 2026-01-19 当天和之后仍有修改（`eb534f8`、`a3e8445`） | 论文图 11 用的是哪一版不确定 | ❓ |

## 7.4 你的记忆 vs 代码 vs 论文

| 你的记忆 | 代码 | 论文 | 结论 |
|---|---|---|---|
| 相对深度约 30–60% | 20–80%（`run_analysis.py:112-113`） | 20–80%（p10，图 1C） | 记忆有误，以 **20–80%** 为准。你记忆中的 **30%** 可能来自另一个阈值：“至少 30% 的 assembly 同时找到上下游参考基因”（p11，`run_analysis.py:117`）——推测 |
| 用两侧保守基因做锚点 | 有两套锚点：(a) 基于 BAM 比对的“最远比对上的侧翼基因”，用于提取序列；(b) 基于 clinker 蛋白相似度的“最近保守基因”，用于界定 idiomorph 做 InterPro | 同代码，分别在 p11 和 p11-12 | ✅ |
| 最后人工筛选 | 代码输出 clinker HTML 和 InterPro 汇总表，没有自动打分 | “These results were manually checked”（p14） | ✅ |

## 7.5 需要你决定的不一致（规则 7：列出，不自行决定）

1. **#27 保守侧翼基因阈值**：论文 >80% identity、>80% assembly；代码 ≥85%、≥60%。哪一个是你想要的？阶段 2 会按代码原样跑。
2. **#29 同源基因最低 identity**：论文 30%，代码 40%。
3. **#31 InterPro 数据库**：论文 PROSITE，代码 Pfam。
4. **#12 侧翼深度过滤**：“upstream or downstream”是“任一侧低就排除”还是“两侧都低才排除”？
5. **#14 上游窗口错位（B1）**：这是代码 bug，不是设计。修复会改变部分结果，按规则 2 需要你同意后才改；阶段 2 先原样跑。
6. **7.3 性能评估公式**：如果论文图 11 直接用了代码算出的 FDR/FPR，数值需要重算。
