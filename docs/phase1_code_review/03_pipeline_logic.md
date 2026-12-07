# 3. 流程逻辑说明

每一步写：做什么 → 外部工具和参数 → 阈值（代码位置）→ 生物学含义 → 需要注意的实现细节。
行号均指原仓库 `extract_allele/Scripts/input_merged_region/` 下的文件（commit `f7ffb5a`）。论文页码指 `Thesis_Zhaoqi.pdf`。

**证据标记**（全部 phase 1 文档通用）：
- **[代码]** 直接读代码得出；**[已验证]** 用最小例子实际运行确认过；
- **[论文 pN]** 论文第 N 页的原文；**[文档]** 外部工具的官方文档或其作者的说明（附链接）；
- **[推测]** 我的推断，后面写明怎么验证。阶段 2 实跑时逐条核实。

## 3.0 全部阈值速查表

| 参数 | 值 | 位置 | 作用 |
|---|---|---|---|
| `lower_limit` | `0.2 × N` | `run_analysis.py:112` | 中等深度下限（论文 p10 一致）；同时用作侧翼基因平均深度的下限（论文 p10-11，“或”的含义见 07 #12） |
| `upper_limit` | `0.8 × N` | `run_analysis.py:113` | 中等深度上限 |
| `base_interval` | `"2"` | `run_analysis.py:125` | `bedtools merge -d 2`：相距 ≤2 bp 的碱基合并 |
| `min_length_region` | 200 | `run_analysis.py:124` | 合并后的中等深度区间长度需 >200（代码实际算的是 `end-start-1`，见问题清单） |
| `min_length_gene` | 300 | `run_analysis.py:121` | 候选 transcript 长度需 >300 bp |
| `min_overlap` | 100 | `run_analysis.py:126` | transcript 与中等深度区间重叠 ≥100 bp |
| 合并距离 | rank 差 ≤2 | `merge_region.py:204` | 相邻或中间只隔 1 个基因的候选基因并为一个区域 |
| `up_num` / `down_num` | 5 / 5 | `run_analysis.py:106-107` | 每侧取 5 个 AUGUSTUS 基因作为锚点候选 |
| 完整覆盖 | read 必须覆盖整个区间 | `analyze_position.py:58-60` | 判断一个 assembly 是否“带有”某段参考序列 |
| 缺失容忍 | 比对长度 ≥ 0.9 × 参考长度 | `analyze_position.py:86` | 区间内缺失 >10% 就不算覆盖 |
| 区间差异 | `< 250 %` | `analyze_position.py:587,606,609` | 两锚点在 assembly 中的距离与参考中距离相差不能超过 250% |
| `minimal_alignment` | `0.3 × N` | `run_analysis.py:117` | 两组中锚点成功的 assembly 总数下限 |
| 每组下限 | `minimal_alignment / 3 = 0.1 × N` | `analyze_position.py:695` | ref 组和 diver 组各自至少这么多 assembly |
| `assembly_num` | 7 | `run_analysis.py:108` | 每组随机抽 7 个 assembly 做 clinker 图 |
| `assembly_num_interpro` | 15 | `run_analysis.py:109` | 每组最多 15 个 assembly 用于 InterPro 分析 |
| `extend` | 5000 | `run_analysis.py:120` | 提取序列时两侧各多取 5 kb |
| `identity_visualization` | 0.3 | `run_analysis.py:128` | clinker 画图时显示的最低蛋白 identity |
| clinker 数据阈值 | 0.01 | `run_analysis.py:283` | 导出比对表时几乎不过滤 |
| `high_threshold` | 0.85 | `run_analysis.py:267` | 判定“保守锚点基因”的 identity。**论文 p11 写 >80%** |
| `basic_threshold` | 0.4 | `run_analysis.py:268` | 判定“同源基因”的 identity。**论文 p12 写 30%** |
| `ratio_threhold` | 0.6 | `run_analysis.py:271` | 锚点基因需在 ≥60% 的 ref 组和 ≥60% 的 diver 组 assembly 中高度保守。**论文 p11 写 >80%** |
| `low_threshold` | 0.6 | `run_analysis.py:269` | **未使用** |
| `transfer_id` | True | `run_analysis.py:122` | **未使用** |
| 锚点搜索次数 | 最多 4 个基因 | `load_clinker_csv.py:185` | 从候选区往外最多试 4 个基因找保守锚点 |
| interval 硬编码 | `interval_difference=250` | `analyze_position.py:587` | 不在 `run_analysis.py` 中，无法从外部改 |

以 N = 10 为例：中等深度 = 2–8 个 assembly；锚点成功的 assembly 总数 ≥ 3；每组 ≥ 1。

---

## 3.1 准备：下载、改名、比对（`prepare_alignment.py`）

**做什么**

1. `download_genomes()` (`:14`)：对 `genome_accessions/{species}.txt` 每一行运行
   `datasets download genome accession {acc} --filename {acc}.zip`，解压出 `*genomic.fna`，保存为 `{acc}_{原文件名}`。
2. `modify_name_path()` (`:109`)：把 `assembly_dir` 里**所有** `.fna` 的序列名改成 `{文件名去掉 genomic.fna}{原序列名}`，即
   `GCA_X.1_GCA_X.1_ASMxxx_CM000169.1`。之后 `analyze_position.py:65-67` 用 `split("_")` 取前两段作为 accession、最后一段作为 contig 名。
3. `download_reference_genome()` (`:120`)：`datasets download genome accession REF --include genome,gff3`。
4. `align_assemblies_to_reference()` (`:235`)：
   ```
   minimap2 -ax asm5 --secondary=no REF.fna asm1.fna asm2.fna ... | samtools view -bS - | samtools sort -o X.sorted.bam
   samtools index X.sorted.bam
   ```
   - `-x asm5`：assembly 对参考的预设。[论文 p9] “allows 5% sequence divergence”。
   - `--secondary=no`：不输出 secondary 比对，但 supplementary（一条 contig 分段比对到多处）仍然输出 [代码 + minimap2 默认行为]。[文档] `bedtools genomecov` 会把 secondary 和 supplementary 都计入深度（[Biostars 220499](https://www.biostars.org/p/220499)）。因此一个 assembly 在重复序列处可贡献 >1 的深度。**[推测] 对 A. fumigatus 影响小**；验证：阶段 2 用 `samtools view -c -f 2048` 统计 supplementary 数量，并比较 `samtools depth` 加 / 不加 `-G 2304` 的深度差异。
   - [代码] 没有 `-t`，minimap2 用默认线程数；全部 assembly 一次性作为 query 输入。
   - 没有 `-t`，minimap2 用默认 3 线程；全部 assembly 一次性作为 query 输入。

**生物学含义** [论文 p9, 图 1A-B]：只有携带与参考相同 idiomorph 的基因组能比对到该位点，携带分化 idiomorph 的不能，于是平衡选择位点表现为中等相对深度；大多数保守区深度高；参考携带罕见 idiomorph 的位点深度低，二者都不是目标。

## 3.2 参考基因组重新注释（AUGUSTUS）

`prepare_augustus_reference()` (`prepare_alignment.py:304`) 调 `run_augustus_on_fasta()` (`make_outputs.py:98`) 两次：

```
augustus --species={augustus_species} --gff3=off REF_genomic.fna > REF_genomic_AUGUSTUS.gff
augustus --species={augustus_species} --gff3=on  REF_genomic.fna > REF_genomic_AUGUSTUS.gff3
```
已存在就跳过。之后 `extract_annotations()` 只留第 3 列为 `transcript` 的行（`--type_annotation_augustus`），RefSeq 注释只留 `mRNA`。

**为什么用 AUGUSTUS 而不是 RefSeq 注释**：[论文 p9] “To ensure the consistency of gene annotation”；[论文 p31] “To maintain consistency across downstream analyses and visualizations, gene models predicted by AUGUSTUS were uniformly applied”。论文 p18、p31 也承认 AUGUSTUS 与 RefSeq 不一致会造成误判（图 10）。[代码] InterPro 步骤直接从 AUGUSTUS GFF3 的注释行（`# protein sequence = [...]`）取蛋白序列（`load_clinker_csv.py:360`）；RefSeq 注释只用来给候选基因挂上 locus_tag 和蛋白 ID。
[推测] AUGUSTUS 的 `--gff3=off` 输出中 transcript 行的第 9 列只有 `g123.t1`（代码注释 `load_reference.py:126` 这样说，代码依赖这一点）。验证：阶段 2 查看实际输出。

## 3.3 深度计算与中等深度区域（`depth_calculation.py`）

1. `bedtools genomecov -ibam BAM -d`（`:17`）→ 每个参考碱基的深度（含深度 0 的位置）。
2. `filter_depth_to_bed()`（`:87`）：保留 `lower_limit ≤ depth ≤ upper_limit`（`:101`，闭区间）。
3. `bedtools merge -d 2 -i filtered_nucleotides.bed`（`:116`）。
4. `filter_region_length()`（`:128`）：保留长度 > 200 的区间。
5. `filter_region_nucleotides()`（`:188`）：从逐碱基深度里取出落在这些区间里的碱基。
6. `calculate_average_depth()`（`:30`）跑两次：
   - 用**全部碱基** → `mean_depth_gene.txt`：每个 AUGUSTUS transcript 的平均深度（之后用来检查侧翼基因是否“正常”）。
   - 用**中等深度区间内的碱基** → `mean_depth_region.txt`：每个 transcript 中“中等深度碱基”的平均深度，以及这类碱基的个数（= 与候选区的重叠长度）。

**生物学含义**：
- 深度 ≈ N：几乎所有菌株都有这段序列（保守区）。
- 深度 ≈ 0：几乎都没有（参考特有的插入、或无法比对）。
- 深度在 20%–80%：只有一部分菌株能比对上。[论文 p10] 这个区间“reflects the intermediate frequency of the reference idiomorph”。[论文 p15, p28] 除了高度分化的 idiomorph，**基因有无多态（presence/absence）和转座子插入（如 Starship）** 同样会被选中，论文把它们也列为候选结果。
- [论文 p31] 已知局限：分化等位型如果以“插入”的形式比对上，不会降低深度，这类位点会漏掉。
- [文档] `genomecov` 不加 `-split` 时，比对中的缺失（CIGAR `D`）也算作覆盖（[bedtools genomecov 文档](https://bedtools.readthedocs.io/en/latest/content/tools/genomecov.html)）。[推测] 所以 asm5 比对里的小缺失不会降低深度，只有比对断开的地方才会。
- 合并间隔 2 bp 和最小长度 200 bp 用来去掉零星碱基的噪音，只留成片的信号。

## 3.4 候选基因 → 候选区域（`merge_region.py`）

1. `process_data_augustus()`（`:2`）读 `mean_depth_region.txt`，第 9 列（AUGUSTUS 属性，如 `g123.t1`）作为 `id`。
2. `filter_candidate()`（`:46`）：
   - transcript 长度 `end-start > 300`（`:61`）；
   - 与中等深度区间重叠碱基数 `≥ 100`（`:66`）；
   - 重叠碱基的平均深度 `lower < depth < upper`（`:70`，**开区间**；由于这些碱基本身都在闭区间内，此条件几乎总成立，只会排除平均值恰好等于边界的基因）。
3. `merge_candidate_position()`（`:123`）：在同一条染色体上按顺序遍历候选基因，若下一个候选基因的 rank（在 AUGUSTUS transcript 列表中的序号）与当前区域最后一个基因的 rank 差 ≤ 2（`:204`），就并入同一个区域，即**相邻或中间只隔一个基因**。区域名 = `首基因-尾基因`，如 `g3347.t1-g3348.t1`。

**生物学含义**：[论文 p14, 图 4C/E] 一个候选位点可以包含多个基因，例如 A. fumigatus 交配型位点的两个 mat 基因、以及参考型 2 个基因 vs 分化型 4 个基因的例子，所以把相邻候选基因合起来作为一个“位点”。允许中间隔一个基因的原因论文没有写，[推测] 是为了容忍中间夹着一个恰好深度不在区间内的基因。

## 3.5 候选区域的验证：锚点和等位分组（`analyze_position.py`）

对每个候选区域（`analyze_all_candidate_position()`，`:633`）：

1. **找侧翼基因** `find_position_seq()`（`:219`）：在 AUGUSTUS transcript 列表中取候选区上游 5 个、下游 5 个基因（**上游窗口有 off-by-one，见问题清单 B1**）。
2. **侧翼深度检查** `filter_up_down_depth()`（`:299`）：上游 5 个基因的平均深度 ≥ `lower_limit` **或** 下游的 ≥ `lower_limit`，否则丢弃 [代码]。论文 p10-11 的理由是这类区域“highly complex … difficult to interpret”；论文的“or”与代码的“或”是否同义见 `07` #12。
3. **查比对** `find_candidate_align()`（`:329`）用 `pysam.fetch` 查候选区和 10 个侧翼基因各自被哪些 assembly 完整覆盖（`extract_align_seq()`，`:27`）：
   - read 必须覆盖整个区间（`:58-60`）；
   - 区间对应到 read 上的长度 ≥ 参考区间长度的 90%（`:86`）；
   - 用 `find_read_coordinate()`（`:103`）根据 CIGAR 把参考坐标换算成 assembly 上的坐标（反向比对再换算成正链坐标）。
4. **分组**：完整覆盖整个候选区的 assembly = **ref_allele 组**（与参考等位型相同）；名单里其他所有 assembly = **diver_allele 组**（分化等位型——注意也包括在该区直接缺失或组装断裂的菌株）。
5. **找锚点** `find_up_down_loci_one_status()`（`:451`）：对每个 assembly，在上游窗口里**从最远的基因开始**找第一个被它覆盖的基因，下游同理；要求上下游锚点落在该 assembly 的**同一条 contig** 上；计算该 assembly 上两锚点间距离 `read_interval` 和参考上的 `ref_interval`，差异 `|ref-read|/ref < 250%` 才保留（`:587`）。
6. **数量检查**：两组锚点成功的 assembly 总数 ≥ `0.3N`（`:689`），且每组 ≥ `0.1N`（`:695`）。两组都必须非空（`:682`）。

**生物学含义**：
- [论文 p11] 候选区高度分化，无法在其他组装里直接定位，所以用两侧比对得上的基因作锚点来找对应位置（图 2A-B）。
- [论文 p10-11] 侧翼深度过低的区域“typically highly complex genomic regions that are difficult to interpret”，因此排除（与代码的“或”逻辑差异见 `07_paper_code_mapping.md` #12）。
- [论文 p11] 少于 30% 的组装能同时找到两侧参考基因的区域被排除。
- 同一 contig、间距差 <250%、每组 ≥0.1N、比对长度 ≥90% 这几条**论文没有写理由**。[推测] 分别用来排除：组装在候选区断开的菌株；锚点落到别处重复拷贝上的错误定位；只有一种等位型的位点；带大缺失的“假完整”比对。验证：阶段 2 统计每条规则各排除了多少区域/菌株，挑几个看 clinker 图。

## 3.6 输出候选表（`make_outputs.py`, `sta_summary.py`）

- `find_region_gene()`（`:13`）：区域 → 与之重叠的 RefSeq mRNA（locus_tag）和 AUGUSTUS transcript → `genomic_region_genes.csv`，以及去重的 locus_tag 列表 `all_candidate_genes.txt`（GO 富集输入）。
- `extract_candidates()`（`:617`）：每个落在通过验证的区域内的候选 AUGUSTUS 基因一行，附 RefSeq 基因/蛋白 ID、深度、深度占比 → `{species}_final_candidates.xlsx`。
- `prepare_statistic_data()`（`sta_summary.py:73`）：深度直方图、带 `depth_percentage` 的基因深度表，供作图。

## 3.7 提取序列 + clinker 可视化

1. `find_allele_sequence_inbetween()`（`make_outputs.py:258`）：每组用 `random.sample` 随机选 ≤7 个 assembly（**没有设随机种子**），按其锚点坐标 ±5 kb 用 Biopython 提取序列，反向比对的做反向互补，写成 `{region}__{acc}__{contig}__{s}-{e}__{ref_allele|diver_allele}.fa`。
2. `annotate_file_path()`（`:131`）：对每个 `.fa` 运行 `augustus --species=X --gff3=on`，生成同名 `.gff3`。
3. 参考基因组的同一段（从上游窗口第一个基因到下游窗口最后一个基因，±5 kb）提取两份：带 AUGUSTUS 注释的 `ref_AUGUSTUS` 和带 RefSeq 注释的 `ref_RefSeq`（`:457, :477`）。
4. `run_clinker_visualization()`（`visualization_clinker.py:4`）：
   ```
   clinker --force {region}/*.gff3 -p results/clinker_results/{region}_plot.html -i 0.3
   ```
   [文档] clinker 读 GFF3 时需要同目录、同名的 FASTA（[clinker README](https://github.com/gamcil/clinker)）；`-i` 是最低比对 identity，默认 0.3；`-p 路径` 生成独立 HTML；`--force` 覆盖已有输出。[论文 p14 图 3 注] identity <30% 的连线不显示。

## 3.8 Idiomorph 提取与 InterPro 注释（`make_outputs.py:744`, `load_clinker_csv.py`）

1. `extract_sequences_interpro()`：每组再随机补最多 8 个没被选过的 assembly（总数 ≤15），同样提取 + AUGUSTUS，再把 3.7 中的文件拷过来。
2. `run_clinker_data()`：`clinker --force *.gff3 -o {region}_data.txt -i 0.01`，导出两两比对表。
3. `load_clinker_csv()`：把 clinker 文本表展平为 CSV（每对比对写正反两行）。
4. `analyze_clinker_results()` → `search_ref_gene()`（`:150`）：只看“参考 AUGUSTUS 片段 vs 其他 assembly”的比对。从候选区首基因向上游（按基因名逆序）、尾基因向下游，最多试 4 个参考基因，找到第一个满足
   “在 ≥60% 的 ref 组 assembly 和 ≥60% 的 diver 组 assembly 中都有 identity ≥0.85 的同源基因”的基因作为**保守锚点**；再用 identity ≥0.4 找出每个 assembly 中对应的同源基因。
5. `find_intermediate()`（`:215`）：在每个 assembly 中取上下游锚点之间的基因作为该菌株的 idiomorph 基因集。
6. `extract_aminoacid()`（`:314`）：从该 assembly 的 AUGUSTUS GFF3 注释行（`# protein sequence = [...]`）取蛋白序列。
7. `interpro_annotation()`（`:445`）：
   ```
   interproscan.sh -f tsv -t p -i {region}_protein.fasta --goterms -appl Pfam -b {out}
   ```
   4 个进程并行（`:528`）。
8. `output_annotation_results()`（`:674`）：每个 assembly 的 idiomorph 基因 → Pfam 结构域 / IPR 名 / GO，按“区域 × 等位类型 × 结构域组合”分组计数 → `results/interpro_annotation.xlsx`。

**生物学含义**：[论文 p11] “To characterize functional differences among idiomorphs”。这一步回答“分化等位型里到底装了什么基因”：比较 ref 组和 diver 组锚点之间基因的结构域组成。
**与论文的差异**：论文写的阈值是 identity >80%、>80% 的组装、同源最低 30%、数据库 PROSITE；代码是 0.85、0.6、0.4、Pfam（详见 `07_paper_code_mapping.md` #27、#29、#31）。

## 3.9 外部工具一览

| 工具 | 步骤 | 命令/参数 | 代码位置 |
|---|---|---|---|
| NCBI `datasets` | 下载 | `download genome accession {acc} --filename …`；参考加 `--include genome,gff3` | `prepare_alignment.py:49,151` |
| minimap2 | 比对 | `-ax asm5 --secondary=no` | `prepare_alignment.py:270` |
| samtools | BAM | `view -bS -`，`sort -o`，`index`，`faidx` | `prepare_alignment.py:271-281`，`run_analysis.py:89` |
| bedtools | 深度 | `genomecov -ibam -d`；`merge -d 2` | `depth_calculation.py:17,116` |
| AUGUSTUS | 注释 | `--species=X --gff3=on/off` | `make_outputs.py:118` |
| pysam | 查比对 | `AlignmentFile.fetch(seq, start, end)` | `analyze_position.py:47-49` |
| Biopython | 提取序列 | `SeqIO.parse`，`reverse_complement` | `make_outputs.py:166-179` |
| clinker | 可视化/比对 | `--force -p html -i 0.3`；`--force -o txt -i 0.01` | `visualization_clinker.py:54,116` |
| InterProScan | 结构域 | `-f tsv -t p --goterms -appl Pfam -b` | `load_clinker_csv.py:461` |
| gffread / eggNOG-mapper | GO 背景（独立脚本） | `gffread -y`；`emapper.py --cpu 8 --go_evidence all` | `go_annotation.py:99,117` |

Python 版本要求：[代码 + PEP 701；已验证在 3.13 下可解析] `merge_region.py:207` 使用了 f-string 内嵌同类引号 `f"{merged_data["start_gene"]}-…"`，只有 Python ≥ 3.12 能解析（PEP 701）。[论文 p9] 当时用的是 Python 3.13.7，阶段 2 用同一版本。
