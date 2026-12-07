# 5. 问题清单

严重程度：🔴 可能改变结果 / 让流程崩溃；🟠 边界情况下出错或影响复现；🟡 代码质量、性能、可读性。
“已验证”表示我用最小例子实际跑过；其余是读代码得出的判断，阶段 2 实跑时再确认。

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
| B1 | 🔴 已验证 | `analyze_position.py:243-247` `find_position_seq()` | 判断 `genes[i-1].start <= start <= genes[i].start` 时，`start` 恰好等于候选区第一个基因 k 的起点，`i=k` 和 `i=k+1` 都成立，最后一次赋值胜出 → `up_position = k+1`。结果上游窗口是 `[k-4 … k]`，**把候选区第一个基因自己当成最近的上游侧翼**，而真正的第 5 个上游基因 `k-5` 被漏掉。下游窗口是正确的。我用 20 个假基因测试：候选区 g10–g11，上游返回 `g6,g7,g8,g9,g10`，下游返回 `g12…g16` | 侧翼深度平均值里混入一个候选基因；锚点在“最远优先”的策略下通常落在 g6，影响不大；但当只有最近的基因能比对时，锚点会落在候选基因自己身上。修复会改变部分结果 |
| B2 | 🔴 已验证 | `analyze_position.py:65-67` + `make_outputs.py:168` | contig 名用 `read_name.split("_")[-1]` 取最后一段。原名带下划线时被截断：`NW_012345.1` → `012345.1`，`scaffold_12` → `12`。之后 `extract_allele_sequence()` 用 **子串匹配** `seq in record.id` 找 contig，`"12"` 会匹配到第一个名字里含 12 的序列 | GenBank 的 `CM…`/`JA…` contig 名没有下划线，所以 A. fumigatus 的 GCA 组装大多不受影响；RefSeq（`NC_`/`NW_`）或 `scaffold_N` 命名的组装会**提取错 contig**。阶段 2 选组装时要检查 |
| B3 | 🟠 | `depth_calculation.py:143` | BED 区间长度应为 `end - start`，代码用 `end - start - 1`，然后 `> 200` | 实际要求长度 ≥ 202 bp，与“>200”差 1 bp，影响极小，但重构时修正会改变边界结果 |
| B4 | 🟠 | `depth_calculation.py:101` vs `merge_region.py:70` | 碱基层面 `lower ≤ d ≤ upper`（闭区间），基因层面 `lower < mean < upper`（开区间） | 当 N 使边界为整数（如 N=10 → 2 和 8），平均深度恰好等于 2.0 或 8.0 的基因被丢掉。逻辑不一致 |
| B5 | 🟠 | `analyze_position.py:321-322` | 侧翼平均深度用 `sum / up_num` 而不是除以实际基因数 | 候选区靠近染色体端部、侧翼不足 5 个时平均值被低估，更容易被过滤 |
| B6 | 🔴 | `make_outputs.py:282` | 只排除 `reference_genome`（GCF accession）；如果列表里有参考的 GenBank 版本 `GCA_000002655.1`，它会被计入 N、算入深度、并作为 ref 组被提取 | 深度阈值、组数统计都会受影响。需要确认以前的列表里是否包含 Af293 的 GCA |
| B7 | 🟠 | `prepare_alignment.py:270`、`analyze_position.py:54-55` | `--secondary=no` 去掉了 secondary，但 supplementary 仍在；`extract_align_seq()` 里过滤 secondary/supplementary 的代码被注释掉 | 一个 assembly 的重复片段可让深度 >1；同一个 assembly 在一个区间可出现两次 |
| B8 | 🟠 | `prepare_alignment.py:66-67`、`calculate_genome_number()` | 下载失败只打印错误继续跑，但 N 仍按列表行数计 | 阈值按 N 算而实际比对的 assembly 更少 → 深度分布整体偏低，悄悄改变结果 |
| B9 | 🟠 | `make_outputs.py:192-200` | 找不到 assembly 时打印警告，然后 `matches[0]` → `IndexError` | 崩溃 |
| B10 | 🔴 复现性 | `analyze_position.py:393` | `random.sample` 没有设随机种子 | clinker 图和 InterPro 结果每次运行都不一样，**阶段 3 无法逐字节对比 baseline**。阶段 2 跑 baseline 时需要先固定种子（会记录为一处修改） |
| B11 | 🟠 | `load_clinker_csv.py:166-174` | 参考基因按**字符串**排序（`"g10.t1" < "g9.t1"`），并用子串 `query_gene in gene` 定位；`count_similar_genes()` 用 `str.contains`（正则 + 子串，`g12` 匹配 `g123.t1`） | 基因号跨位数（如 g999→g1000）或前缀相同时选错锚点 |
| B12 | 🟠 | `load_clinker_csv.py:215-238` | `find_intermediate()` 中 `start_pos`/`end_pos` 没有初始化，找不到时 `UnboundLocalError`；基因顺序取的是 clinker 表中出现顺序而不是基因组位置（注释写着“should be ok”） | 崩溃或中间基因集合不准 |
| B13 | 🟠 | `load_clinker_csv.py:500-514` | `candidate_dict` 只在循环里赋值；若所有区域都找不到锚点 → `UnboundLocalError` | 小数据集（10 个基因组）很可能触发 |
| B14 | 🟠 | `visualization_clinker.py:124` | `run_clinker_data()` 返回 `output_data`，没有子目录时未定义 | 崩溃（返回值没人用，但异常会抛出） |
| B15 | 🟠 | `load_clinker_csv.py:561` | InterProScan TSV 某行没有第 14 列（GO）时 `row_dict["go_terms"]` → `KeyError` | 取决于 InterProScan 版本 |
| B16 | 🟡 | `make_outputs.py:58,552` | 判断基因与区域重叠只看“基因起点或终点落在区域内”，漏掉完全跨越区域的长基因 | 少报 RefSeq 基因 |
| B17 | 🟡 | `make_outputs.py:354,390` | 用最后一个注释的 `end` 当染色体末端截断提取范围 | 应该用 `.fai` 长度 |
| B18 | 🟠 | `prepare_alignment.py:109-118` | `modify_name_path()` 每次运行改写目录里**所有** `.fna`；现在因为每次都重新下载才没出问题，一旦加“已下载就跳过”就会出现重复前缀 | 阶段 3 加断点续跑时必须一起改 |
| B19 | 🟡 | 多处 `subprocess.run` 无 `check=True` | `samtools faidx`（`run_analysis.py:89`）、`cp`、`interproscan.sh`、`gffread`、`emapper.py` 失败不报错 | 静默失败 |
| B20 | 🟡 | `make_outputs.py:708`、`load_clinker_csv.py:532` | `str.strip(".fa")` / `strip(".fasta")` 按**字符集合**去掉两端字符，不是去后缀 | 目前文件名恰好不受影响，名字以 a/f/s/t 开头就会出错 |
| B21 | 🟡 | `sta_summary.py:77-79` | N 按 `readlines()` 计（含空行），与 `calculate_genome_number()`（不含空行）不一致 | `depth_percentage` 可能略偏 |
| B22 | 🟡 | `analyze_position.py:49,120` | GFF 是 1-based，pysam `fetch` 是 0-based，坐标直接混用 | ±1 bp，几乎无影响 |
| B23 | 🟡 | `merge_region.py:207` | f-string 内嵌同类引号，**需要 Python ≥ 3.12** | 旧环境直接 `SyntaxError` |
| B24 | 🟡 | `analyze_position.py:243-251` | `find_position_seq()` 假设注释按 end 也有序；候选区在第一个/最后一个基因时 `up_position`/`down_position` 可能为 0 而被丢弃 | 端部候选被漏掉 |
| B25 | 🟡 | `a_validate_tool.py:196` | `prepare_statistic_data()` 的 `gene_depth` 和 `gene_region_depth` 参数顺序传反 | 验证工具里的统计文件内容互换 |
| B26 | 🟠 | `a_validate_tool.py:407,416` | TN 写成 `gene_num - num_BS_genes`（应为 `gene_num - TP - FP - FN`）；FDR 写成 `FP / num_BS_genes`（应为 `FP / (TP + FP)`）；FPR 因此也不对 | 如果论文里的灵敏度/FDR 图来自这里，数值需要重算 |
| B27 | 🟡 | `doublecheck_alignment.py:54` | 调用 `align_assemblies_to_reference()` 少传一个参数 | 该模块无法运行（主流程未调用） |
| B28 | 🟡 | `prepare_alignment.py:349-357` | `__main__` 调用 `prepare_analyze_alignment()` 参数完全不对 | 调试代码无法运行 |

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
| AUGUSTUS 跑两遍 | `prepare_augustus_reference()` 对整个参考基因组分别输出 GFF 和 GFF3 | 只跑 `--gff3=on`，再转换，节省一半时间（需确认两次输出完全一致，AUGUSTUS 是确定性的，应当一致） |

## E. 性能瓶颈（阶段 4 的大数据集会放大）

| 位置 | 问题 | 量级 |
|---|---|---|
| `depth_calculation.py:188` `filter_region_nucleotides()` | 对 ~2900 万行逐碱基文件，每行线性扫描该染色体全部区间：O(碱基数 × 区间数) 的纯 Python | 很可能是最慢的一步 |
| `depth_calculation.py:30` `calculate_average_depth()` | 每个 transcript 对整条染色体的 DataFrame 做布尔筛选：O(基因数 × 染色体长度)，而且跑两遍 | ~1 万基因 × 百万行 |
| `bedtools genomecov -d` | 输出每个碱基一行（~29 Mb → ~1 GB 文本）；`sta_summary.count_base_depth` 又 `readlines()` 整个文件读两遍 | 内存/IO |
| AUGUSTUS 全基因组 ×2 | 见上 | 小时级 |
| minimap2 | 没有 `-t`，默认 3 线程 | 可加速 |
| `make_outputs.py:166` | 每次提取都用 `SeqIO.parse` 从头扫描整个 assembly | 应改用 `samtools faidx` / `pysam.FastaFile` |
| `analyze_position.py:47,664` | 每次查询都重新打开 BAM；每个候选区都重建 `gene_data_dict` | 小 |
| 无断点续跑 | 下载、比对、深度每次全部重跑；只有 AUGUSTUS 和 InterProScan 检查已有输出 | 调试时浪费大 |

## F. 论文与代码对照

我还**没有拿到论文**（见 `07_paper_code_mapping.md`）。下面先对照 `run_analysis.py` 内的方法注释（`:75-83, 131-139, 166-170, 181-195, 250-256`），它读起来就是方法部分的草稿：

| 方法注释的说法 | 代码实际 | 差异 |
|---|---|---|
| “retain only annotations corresponding to mRNA”（`:81`） | AUGUSTUS 保留的是 `transcript`，RefSeq 保留 `mRNA` | 措辞不一致 |
| “merged regions longer than 200 bp”（`:136`） | `end-start-1 > 200` | 差 1 bp（B3） |
| “overlap … by more than 100 bp”（`:137`） | `included_bases >= 100` | “more than” vs ≥ |
| “select the genes farthest from the candidate region as reference genes”（`:189-190`） | 每个 assembly 单独选：从最远基因起找**第一个它能完整比对上的**基因；上游窗口错位一位（B1） | 描述过于简化；B1 是代码问题 |
| “Assemblies that fully map … ref idiomorph; other assemblies … divergent”（`:184-185`） | “完整”还要求比对长度 ≥90%；divergent 组包括在该区缺失或组装断开的 assembly，但之后要求同一 contig 上有两侧锚点才计入 | 方法里没写 90% 规则和锚点要求 |
| 未提及 | 侧翼平均深度 ≥0.2N（至少一侧）、区间差 <250%、总数 ≥0.3N、每组 ≥0.1N | 这些筛选条件在方法注释里没有出现，论文里是否写了需要核对 |
| “Randomly sample n = 7”（`:191`） | 正确，但无随机种子（B10），参考的 GCA 版本可能被抽中（B6） | — |
| (5) “nearest conserved reference genes”（`:252`） | 从候选区往外最多试 4 个基因，identity ≥0.85 且在两组各 ≥60% 的 assembly 中存在；同源判定 identity ≥0.4 | 阈值未写入方法注释 |

## G. 需要你回忆或确认的细节

1. **论文是哪一篇？** 请给我 PDF 或服务器路径。我查到的 Auxier 等 2024 MBE（het 基因的窄足迹）的方法是 BLAST + Tajima's D，并没有这套“多组装比对深度扫描”，所以应该是另一篇（你的论文/学位论文？）。
2. 以前跑 A. fumigatus 时，`genome_accessions/aspergillus_fumigatus.txt` 里是否包含 Af293 自己的 GCA（`GCA_000002655.1`）？（B6）
3. 用的 Python 版本？`merge_region.py:207` 需要 ≥3.12（B23）。
4. AUGUSTUS 用的 `--species` 是 `aspergillus_fumigatus` 吗？版本？
5. 0.2/0.8 的深度阈值是怎么定的？`a_validate_tool.py` 的子抽样结果是否已写进论文（若是，B26 的 FDR/TN 公式问题会影响那张图）？
6. divergent 组包含“在该区缺失”的菌株，这是有意的吗？presence/absence 多态是否也算你想要的平衡选择信号？
7. 阶段 2 是否要跑完整的第 (5) 步（InterProScan）？Pegasus 上是否装有 InterProScan 及其数据库（体积很大）？如果没有，阶段 2 可以先跑到 clinker 为止。
8. `go_annotation.py`（eggNOG + GO）和 `a_validate_tool.py` 是否属于阶段 2/3 的范围？
9. WUR 服务器（`/lustre/BIF/nobackup/leng010/test/`）上以前的运行结果还在吗？如果能拿到一份旧的 `final_candidates.xlsx`，可以作为额外参照。
