# 5. 问题清单

严重程度：🔴 可能改变结果 / 让流程崩溃；🟠 边界情况下出错或影响复现；🟡 代码质量、性能、可读性。
证据标记同 `03_pipeline_logic.md`：**[已验证]** 用最小例子实际跑过；**[代码]** 读代码得出，逻辑确定但没实际运行；**[文档]** 外部工具文档；**[论文 pN]**；**[推测]** 我的推断，附验证方法。阶段 2 实跑时逐条核实。

## A. 硬编码路径

主流程 `run_analysis.py` 本身没有硬编码路径（全部从 `--base_path` 拼出），但子目录结构完全写死。以下是写死的绝对路径：

| 文件:行 | 路径 | 影响 |
|---|---|---|
| `go_annotation.py:245` | `/lustre/BIF/nobackup/leng010/dataset/go_term/go.obo` | 🔴 在**函数体内**，不在 `__main__`，换服务器必坏 |
| `go_annotation.py:280` | `/lustre/BIF/nobackup/leng010/test` | 🟠 `__main__` 中，`base_path` 不能从命令行传 |
| `a_validate_tool.py:335` | `/lustre/BIF/nobackup/leng010/test/{species}_test` | 🔴 在 `loop_whole_analysis()` 函数体内 |
| `a_validate_tool.py:520-525` | 同上 + `…/statistics_data/all_candidate_genes.txt` | 🟠 `__main__` |
| `depth_calculation.py:287`、`prepare_alignment.py:341`、`make_outputs.py:789,804`、`visualization_clinker.py:129`、`sta_summary.py:112-113`、`load_reference.py:233`、`load_clinker_csv.py:959,981`、`doublecheck_alignment.py:65`、`identify_het_gene.py:10` | `/lustre/BIF/nobackup/leng010/...` | 🟡 都在 `__main__` 调试片段里 |
| `go_annotation.py:114` | `emapper.py`，注释要求先 `conda activate eggnog` | 🟡 环境依赖写在注释里 |

其他写死的结构：`{base_path}/genome_accessions/{species}.txt`、所有中间目录名、`interproscan.sh` 必须在 PATH 中。

## B. 潜在 bug

| # | 级别 | 位置 | 问题 | 影响 |
|---|---|---|---|---|
| B1 | 🔴 [已验证] | `analyze_position.py:243-247` `find_position_seq()` | 判断 `genes[i-1].start <= start <= genes[i].start` 时，`start` 恰好等于候选区第一个基因 k 的起点，`i=k` 和 `i=k+1` 都成立，最后一次赋值胜出 → `up_position = k+1`。结果上游窗口是 `[k-4 … k]`，**把候选区第一个基因自己当成最近的上游侧翼**，而真正的第 5 个上游基因 `k-5` 被漏掉。下游窗口是正确的。我用 20 个假基因测试：候选区 g10–g11，上游返回 `g6,g7,g8,g9,g10`，下游返回 `g12…g16` | [代码] 侧翼深度平均值里混入一个候选基因；当只有最近的“上游基因”能比对时，锚点会落在候选基因自己身上。[推测] 多数区域锚点取最远的 g6，影响不大。验证：阶段 2 统计上游锚点 rank=5 的区域数。论文 p11 说的是“五个上游基因”，所以这是代码 bug，修复需你同意 |
| B2 | 🔴 [已验证] | `analyze_position.py:65-67` + `make_outputs.py:168` | contig 名用 `read_name.split("_")[-1]` 取最后一段。原名带下划线时被截断：`NW_012345.1` → `012345.1`，`scaffold_12` → `12`。之后 `extract_allele_sequence()` 用 **子串匹配** `seq in record.id` 找 contig，`"12"` 会匹配到第一个名字里含 12 的序列 | [代码] 带下划线 contig 名的组装会提取错 contig。[推测] GenBank 的 `CM…`/`JA…` 类 contig 名没有下划线，所以 A. fumigatus 的 GCA 组装大多不受影响。验证：阶段 2 选组装后 `grep '>' *.fna | grep -c _` 检查原始 contig 名 |
| B3 | 🟠 [代码] | `depth_calculation.py:143` | BED 区间长度应为 `end - start`，代码用 `end - start - 1`，然后 `> 200` | 实际要求长度 ≥ 202 bp，与“>200”差 1 bp。论文正文没写长度阈值（只在图 1C 提到按长度排除）。修正会改变边界结果，需你同意 |
| B4 | 🟠 [代码] | `depth_calculation.py:101` vs `merge_region.py:70` | 碱基层面 `lower ≤ d ≤ upper`（闭区间），基因层面 `lower < mean < upper`（开区间） | 当 N 使边界为整数（如 N=10 → 2 和 8），平均深度恰好等于 2.0 或 8.0 的基因被丢掉。逻辑不一致 |
| B5 | 🟠 [代码] | `analyze_position.py:321-322` | 侧翼平均深度用 `sum / up_num` 而不是除以实际基因数 | 候选区靠近染色体端部、侧翼不足 5 个时平均值被低估，更容易被过滤 |
| B6 | 🔴 [代码] | `make_outputs.py:282` | 只排除 `reference_genome`（GCF accession）；如果列表里有参考的 GenBank 版本 `GCA_000002655.1`，它会被计入 N、算入深度、并作为 ref 组被提取 | 深度阈值、组数统计都会受影响。[推测] 若包含，它永远进 ref 组，相当于多一个“必然比对上”的样本。需要你确认以前的列表里是否包含 Af293 的 GCA |
| B7 | 🟠 [代码 + 文档] | `prepare_alignment.py:270`、`analyze_position.py:54-55` | `--secondary=no` 去掉了 secondary，但 supplementary 仍在；`extract_align_seq()` 里过滤 secondary/supplementary 的代码被注释掉 | [文档] genomecov 计入 supplementary（[Biostars 220499](https://www.biostars.org/p/220499)）。一个 assembly 的重复片段可让深度 >1；同一个 assembly 在一个区间可出现两次。[推测] 影响小；验证方法见 03 §3.1 |
| B8 | 🟠 [代码] | `prepare_alignment.py:66-67`、`calculate_genome_number()` | 下载失败只打印错误继续跑，但 N 仍按列表行数计 | 阈值按 N 算而实际比对的 assembly 更少 → 深度分布整体偏低，悄悄改变结果 |
| B9 | 🟠 [代码] | `make_outputs.py:192-200` | 找不到 assembly 时打印警告，然后 `matches[0]` → `IndexError` | 崩溃 |
| B10 | 🔴 复现性 [代码] | `analyze_position.py:393` | `random.sample` 没有设随机种子 | clinker 图和 InterPro 结果每次运行都不一样，**阶段 3 无法逐字节对比 baseline**。阶段 2 跑 baseline 时需要先固定种子（会记录为一处修改） |
| B11 | 🟠 [代码] | `load_clinker_csv.py:166-174` | 参考基因按**字符串**排序（`"g10.t1" < "g9.t1"`），并用子串 `query_gene in gene` 定位；`count_similar_genes()` 用 `str.contains`（正则 + 子串，`g12` 匹配 `g123.t1`） | 基因号跨位数（如 g999→g1000）或前缀相同时选错锚点 |
| B12 | 🟠 [代码] | `load_clinker_csv.py:215-238` | `find_intermediate()` 中 `start_pos`/`end_pos` 没有初始化，找不到时 `UnboundLocalError`；基因顺序取的是 clinker 表中出现顺序而不是基因组位置（注释写着“should be ok”） | 崩溃或中间基因集合不准 |
| B13 | 🟠 [代码] | `load_clinker_csv.py:500-514` | `candidate_dict` 只在循环里赋值；若所有区域都找不到锚点 → `UnboundLocalError` | 小数据集（10 个基因组）很可能触发 |
| B14 | 🟠 [代码] | `visualization_clinker.py:124` | `run_clinker_data()` 返回 `output_data`，没有子目录时未定义 | 崩溃（返回值没人用，但异常会抛出） |
| B15 | 🟠 [推测] | `load_clinker_csv.py:561` | InterProScan TSV 某行没有第 14 列（GO）时 `row_dict["go_terms"]` → `KeyError` | 取决于 InterProScan 输出格式。验证：阶段 2 若跑 InterProScan，检查 TSV 每行列数 |
| B16 | 🟡 [代码] | `make_outputs.py:58,552` | 判断基因与区域重叠只看“基因起点或终点落在区域内”，漏掉完全跨越区域的长基因 | 少报 RefSeq 基因 |
| B17 | 🟡 [代码] | `make_outputs.py:354,390` | 用最后一个注释的 `end` 当染色体末端截断提取范围 | 应该用 `.fai` 长度 |
| B18 | 🟠 [代码] | `prepare_alignment.py:109-118` | `modify_name_path()` 每次运行改写目录里**所有** `.fna`；现在因为每次都重新下载才没出问题，一旦加“已下载就跳过”就会出现重复前缀 | 阶段 3 加断点续跑时必须一起改 |
| B19 | 🟡 [代码] | 多处 `subprocess.run` 无 `check=True` | `samtools faidx`（`run_analysis.py:89`）、`cp`、`interproscan.sh`、`gffread`、`emapper.py` 失败不报错 | 静默失败 |
| B20 | 🟡 [代码] | `make_outputs.py:708`、`load_clinker_csv.py:532` | `str.strip(".fa")` / `strip(".fasta")` 按**字符集合**去掉两端字符，不是去后缀 | 目前文件名恰好不受影响，名字以 a/f/s/t 开头就会出错 |
| B21 | 🟡 [代码] | `sta_summary.py:77-79` | N 按 `readlines()` 计（含空行），与 `calculate_genome_number()`（不含空行）不一致 | `depth_percentage` 可能略偏 |
| B22 | 🟡 [代码] | `analyze_position.py:49,120` | GFF 是 1-based，pysam `fetch` 是 0-based，坐标直接混用 | ±1 bp，几乎无影响 |
| B23 | 🟡 [代码 + PEP 701] | `merge_region.py:207` | f-string 内嵌同类引号，**需要 Python ≥ 3.12** | 旧环境直接 `SyntaxError`。论文 p9 用的是 Python 3.13.7，没有矛盾 |
| B24 | 🟡 [代码] | `analyze_position.py:243-251` | `find_position_seq()` 假设注释按 end 也有序；候选区在第一个/最后一个基因时 `up_position`/`down_position` 可能为 0 而被丢弃 | 端部候选被漏掉 |
| B25 | 🟡 [代码] | `a_validate_tool.py:196` | `prepare_statistic_data()` 的 `gene_depth` 和 `gene_region_depth` 参数顺序传反 | 验证工具里的统计文件内容互换 |
| B26 | 🟠 [代码 + 论文 p13] | `a_validate_tool.py:407,416` | TN 写成 `gene_num - num_BS_genes`（应为 `gene_num - TP - FP - FN`）；FDR 写成 `FP / num_BS_genes`（应为 `FP / (TP + FP)`）；FPR 因此也不对 | 论文 p13 定义 TN 为“两个集合中都没有的基因”，代码与之不符。[推测] 论文图 11 可能在 R 里重新计算过，R 脚本不在仓库中，需要你确认 |
| B27 | 🟡 [代码] | `doublecheck_alignment.py:54` | 调用 `align_assemblies_to_reference()` 少传一个参数 | 该模块无法运行（主流程未调用） |
| B28 | 🟡 [代码] | `prepare_alignment.py:349-357` | `__main__` 调用 `prepare_analyze_alignment()` 参数完全不对 | 调试代码无法运行 |
| B29 | 🟠 [文档 + 论文 p31] | `depth_calculation.py:17` | `bedtools genomecov` 不加 `-split` 时，比对内部的缺失（CIGAR `D`）也计为覆盖（[文档](https://bedtools.readthedocs.io/en/latest/content/tools/genomecov.html)）；对应地，分化等位型以插入（`I`）形式比对上时也不降低深度。论文 p31 已把后者列为局限 | 这是设计层面的问题，不算 bug。[推测] 只有比对断开处深度才会下降。改不改需你决定 |

## C. 死代码 / 未使用变量

| 位置 | 内容 |
|---|---|
| `test_script.py` | `run_analysis.py` 的旧副本（diff 只差注释），整个文件可删 |
| `identify_het_gene.py` | 只有路径变量 |
| `doublecheck_alignment.py` | 被 `run_analysis.py:31` import 但从未调用；且与 `make_outputs.annotate_file_path` **同名不同义** |
| `depth_calculation.py:154` `filter_region_nucleotides_not_used()` | 名字就写着不用 |
| `make_outputs.py:327` `extract_reference_seq_augustus()` | 调用处已注释掉 |
| `prepare_alignment.py:312` `run_bedtools_depth()` | 只在坏掉的 `__main__` 中用 |
| `load_clinker_csv.py:801-950` `extract_domain_info`、`extract_genes_by_keywords`、`extract_by_multi_keywords` | 只在 `__main__`（het 结构域筛选实验）使用 |
| `run_analysis.py:72` `filtered_region_nucleotides` | 路径错且未使用 |
| `run_analysis.py:122` `transfer_id`、`:269` `low_threshold` | 未使用 |
| `run_analysis.py:150,163,217` `annotation_dict_refseq`、`mrna_dict`、`summary_genes` | 计算了但未使用 |
| `run_analysis.py:99` `count_gff_features(gff_augustus)` | 只打印 |
| `--ID_augustus_label` | 实际无效（见参数表） |
| `merge_region.py:22` `all_keys`、`load_reference.py:72` `attr_dict`、`load_clinker_csv.py:125-127` 空循环、`:418-420` 注释掉的字符串块 | 残留 |
| 文档字符串与事实不符 | `merge_region.py:4` 和 `analyze_position.py:376` 写 “not used”，但都在用 |

## D. 重复逻辑

| 重复 | 位置 | 建议 |
|---|---|---|
| 整个主流程 | `run_analysis.py` / `test_script.py` / `a_validate_tool.py:52-198` | 主流程写一次，验证工具调用它并传入 assembly 列表 |
| GFF 解析 | `load_reference.read_gff` / `read_gff_augustus` / `go_annotation.find_background_genes` / `depth_calculation.calculate_average_depth`（pandas 再读一遍） | 一个 GFF 读取函数 |
| clinker 调用 | `run_clinker_visualization` / `run_clinker_data` 90% 相同 | 一个函数，参数区分 `-p` / `-o` |
| `find_genome_assembly_path` | `make_outputs.py:192` 和 `load_clinker_csv.py:295`，同名但匹配规则不同 | 合并 |
| `annotate_file_path` | `make_outputs.py:131` 和 `doublecheck_alignment.py:159`，同名完全不同功能 | 重命名 |
| 下载 | `download_genomes` / `download_reference_genome` | 合并 |
| 序列提取 | `find_allele_sequence_inbetween` / `extract_sequence_interpro`；`extract_reference_allele_ref` / `_augustus` | 参数化 |
| 关键字筛选 | `extract_genes_by_keywords` / `extract_by_multi_keywords` | 合并 |
| AUGUSTUS 跑两遍 | `prepare_augustus_reference()` 对整个参考基因组分别输出 GFF 和 GFF3 | 只跑 `--gff3=on`，再转换，节省一半时间。[推测] 两次预测的基因模型相同，只是格式不同；验证：阶段 2 比较两份输出的基因坐标。是否合并需你同意 |

## E. 性能瓶颈（阶段 4 的大数据集会放大）

复杂度来自 [代码]；“量级”一列全部是 **[推测]**，阶段 2 会给每一步计时来验证。

| 位置 | 问题 | 量级 |
|---|---|---|
| `depth_calculation.py:188` `filter_region_nucleotides()` | 对 ~2900 万行逐碱基文件，每行线性扫描该染色体全部区间：O(碱基数 × 区间数) 的纯 Python | 很可能是最慢的一步 |
| `depth_calculation.py:30` `calculate_average_depth()` | 每个 transcript 对整条染色体的 DataFrame 做布尔筛选：O(基因数 × 染色体长度)，而且跑两遍 | ~1 万基因 × 百万行 |
| `bedtools genomecov -d` | 输出每个碱基一行（~29 Mb → ~1 GB 文本）；`sta_summary.count_base_depth` 又 `readlines()` 整个文件读两遍 | 内存/IO |
| AUGUSTUS 全基因组 ×2 | 见上 | 小时级 |
| minimap2 | 没有 `-t`，用默认线程数（[推测] 3） | 可加速 |
| `make_outputs.py:166` | 每次提取都用 `SeqIO.parse` 从头扫描整个 assembly | 应改用 `samtools faidx` / `pysam.FastaFile` |
| `analyze_position.py:47,664` | 每次查询都重新打开 BAM；每个候选区都重建 `gene_data_dict` | 小 |
| 无断点续跑 | 下载、比对、深度每次全部重跑；只有 AUGUSTUS 和 InterProScan 检查已有输出 | 调试时浪费大 |

## F. 论文与代码不一致之处

完整的逐项对照见 [`07_paper_code_mapping.md`](07_paper_code_mapping.md)。按规则 7，下面只列出，不做决定。

| # | 内容 | 论文 | 代码 | 证据 |
|---|---|---|---|---|
| F1 | 保守侧翼基因的 identity | >80%（p11） | ≥0.85（`run_analysis.py:267`） | [论文 + 代码] |
| F2 | 保守侧翼基因需出现的 assembly 比例 | >80%（p11） | ≥0.6（`run_analysis.py:271`） | [论文 + 代码] |
| F3 | 同源基因最低 identity | 30%（p12） | ≥0.4（`run_analysis.py:268`） | [论文 + 代码] |
| F4 | InterPro 数据库 | PROSITE（p12） | Pfam（`load_clinker_csv.py:461-462,563-564`） | [论文 + 代码] |
| F5 | 侧翼深度过滤 | “upstream **or** downstream” <20% 则排除（p10-11），可读作任一侧低就排除 | 两侧都 <20% 才排除（`analyze_position.py:323`） | [论文 + 代码]，论文措辞有歧义 |
| F6 | 上游窗口 | 5 个上游基因（p11） | 实际是 4 个上游基因 + 候选区第一个基因（B1） | [已验证] |
| F7 | 注释与抽样顺序 | 先注释全部提取序列，再抽 7+7（p11） | 先抽 7+7，只注释被抽中的 | [论文 + 代码]；[推测] 不影响图的内容 |
| F8 | 性能评估 TN 定义 | 两个集合都没有的基因（p13） | `gene_num - num_BS_genes`（B26） | [论文 + 代码] |
| F9 | 子抽样规模 | 10…200, 300（p13） | 多一个 250（`a_validate_tool.py:500`） | [论文 + 代码] |
| F10 | 论文未写、代码有的筛选 | — | 基因长度 >300；区域长度 >200；比对长度 ≥90%；锚点同一 contig；间距差 <250%；每组 ≥0.1N；锚点最多试 4 个；InterPro 每组 ≤15 个 assembly | [代码] |
| F11 | 你的记忆 | 30–60% 深度 | 论文和代码都是 20–80% | [论文 p10 + 代码] |

## G. 需要你回忆或确认的细节

1. **F1–F5**：论文和代码不一致的阈值和数据库，以哪个为准？阶段 2 会先按代码原样跑（规则 2），结果出来后再决定要不要改。
2. 以前跑 A. fumigatus 时，`genome_accessions/aspergillus_fumigatus.txt` 里是否包含 Af293 自己的 GCA（`GCA_000002655.1`）？（B6）
3. 论文的 R 脚本（图 11 性能评估、图 12-16 统计图、GO 富集）在哪里？原仓库里没有。图 11 的 FDR/FPR 是直接用 `a_validate_tool.py` 的列，还是在 R 里重算的？（B26）
4. AUGUSTUS 当时用的 `--species` 是 `aspergillus_fumigatus` 吗？版本？
5. divergent 组包含“该区缺失”的菌株。论文 p15、p28 把 presence/absence 多态也作为结果展示，所以我理解这是有意的；请确认。
6. 阶段 2 是否要跑完整的第 (5) 步（InterProScan）？服务器上是否已有 InterProScan 及其数据库（体积很大）？如果没有，阶段 2 先跑到 clinker 为止。
7. `go_annotation.py`（eggNOG + GO）和 `a_validate_tool.py` 是否属于阶段 2/3 的范围？
8. 以前在 WUR 服务器（`/lustre/BIF/nobackup/leng010/test/`）上的运行结果还能拿到吗？论文表 1 给出 A. fumigatus 有 65 个候选基因（用的基因组数量论文没写，p13 只说每个物种 >100 个），如果有当时的 `final_candidates.xlsx`，阶段 2 可以拿来对照。
