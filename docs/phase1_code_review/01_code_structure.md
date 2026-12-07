# 1. 代码结构图（调用关系）

本文件内容全部来自读代码 [代码]；“未被调用”等结论用 `grep` 核对过 import 和调用点。

范围：原仓库 `BenAuxier/long_term_balancing`（commit `f7ffb5a`）下的
`extract_allele/Scripts/input_merged_region/`。该目录是自包含的：所有 import 都指向同目录下的模块，
没有调用 `input_gene_region/` 或 `not used/` 里的代码。外部依赖只有 Python 包（pandas、pysam、Biopython、openpyxl）
和命令行工具（datasets、minimap2、samtools、bedtools、AUGUSTUS、clinker、InterProScan）。

## 1.1 文件清单与角色

| 文件 | 行数 | 角色 | 是否被主流程使用 |
|---|---:|---|---|
| `run_analysis.py` | 366 | **主入口**。argparse 读取参数 → `run_whole_analysis()` 串起全部步骤 | ✅ 入口 |
| `prepare_alignment.py` | 359 | 下载参考基因组/assembly，改 FASTA 头，minimap2 比对，过滤 GFF，调用 AUGUSTUS 注释参考基因组 | ✅ |
| `depth_calculation.py` | 309 | bedtools genomecov 计算逐碱基深度，筛中等深度碱基，合并成区域，算每个基因的平均深度 | ✅ |
| `load_reference.py` | 236 | 读 GFF（RefSeq / AUGUSTUS 两套解析器），建 ID 对照表 | ✅ |
| `merge_region.py` | 257 | 读深度结果，过滤候选基因，按基因 rank 合并成候选区域 | ✅ |
| `analyze_position.py` | 712 | 对每个候选区域找上下游 5 个基因，用 pysam 查哪些 assembly 比对上，分 ref/divergent 两组，找锚点 | ✅ |
| `make_outputs.py` | 808 | 输出候选基因表（CSV/XLSX），从各 assembly 提取区域序列，跑 AUGUSTUS，提取参考区段的 fa+gff3 | ✅ |
| `visualization_clinker.py` | 129 | 每个候选区域跑 clinker：一次出 HTML 图，一次出比对表 | ✅ |
| `load_clinker_csv.py` | 1013 | 解析 clinker 比对表，找保守锚点基因，提取中间基因的蛋白，跑 InterProScan，汇总成 Excel | ✅（后半部分 `extract_domain_info` 等只在 `__main__` 用）|
| `sta_summary.py` | 138 | 生成统计用的深度直方图和基因深度 CSV，拷贝结果 | ✅ |
| `doublecheck_alignment.py` | 70 | 把提取的序列重新比对到参考 | ❌ 只被 import，从未调用；且调用签名错误 |
| `go_annotation.py` | 296 | gffread 提取全基因组蛋白 → eggNOG-mapper → GO 注释（GO 富集背景，对应论文 2.3 节） | ❌ 独立脚本，需单独运行 |
| `a_validate_tool.py` | 540 | 子抽样验证（10~300 个基因组 × 12 次重复）算灵敏度/FDR，对应论文 2.2 节 | ❌ 独立脚本 |
| `test_script.py` | 298 | `run_analysis.py` 的旧副本，几乎逐行相同 | ❌ 重复代码 |
| `identify_het_gene.py` | 28 | 只有 `__main__` 里的路径变量，没有逻辑 | ❌ 死代码 |
| `not_used/*.py` | — | 各物种的旧启动脚本（写死参数后调用 `run_whole_analysis`）和 debug 脚本 | ❌ |

## 1.2 模块级调用关系

```mermaid
flowchart LR
    RA["run_analysis.py<br/>__main__ → run_whole_analysis()"]

    PA[prepare_alignment.py]
    DC[depth_calculation.py]
    LR[load_reference.py]
    MR[merge_region.py]
    AP[analyze_position.py]
    MO[make_outputs.py]
    VC[visualization_clinker.py]
    LC[load_clinker_csv.py]
    SS[sta_summary.py]
    DA["doublecheck_alignment.py<br/>(imported, never called)"]

    RA --> PA & DC & LR & MR & AP & MO & VC & LC & SS
    RA -.-> DA
    PA -->|run_augustus_on_fasta| MO
    AP -->|dict_gene_data| MR
    MO -->|read_gff, read_gff_augustus| LR
    MO -->|random_select_assembly| AP
    DA -->|align_assemblies_to_reference| PA

    subgraph standalone["独立脚本（不在主流程）"]
        GO[go_annotation.py] --> LR
        GO --> LC
        VT[a_validate_tool.py] --> PA & DC & MR & LR & AP & MO & SS
        TS["test_script.py<br/>(run_analysis 副本)"]
        HG[identify_het_gene.py]
    end

    classDef dead fill:#eee,stroke:#999,color:#666
    class DA,TS,HG dead
```

注意循环依赖风险：`prepare_alignment` → `make_outputs` → `analyze_position` → `merge_region`，
`make_outputs` 还 import `load_reference`。目前没有真正的循环，但 `run_augustus_on_fasta`
放在 `make_outputs.py` 里而被准备阶段调用，位置不合理（阶段 3 应移到 `utils/` 或 `annotation.py`）。

## 1.3 函数级调用树（主流程，按执行顺序）

```mermaid
flowchart TD
    M["run_analysis.py:290 __main__<br/>argparse"] --> W["run_whole_analysis()<br/>run_analysis.py:36"]

    W --> S1["(1) prepare_analyze_alignment()<br/>prepare_alignment.py:287"]
    S1 --> S1a["download_genomes()  :14<br/>datasets download genome"]
    S1 --> S1b["modify_name_path() :109<br/>→ process_fna_file() :77<br/>给每条序列名加 assembly 前缀"]
    S1 --> S1c["download_reference_genome() :120<br/>datasets … --include genome,gff3"]
    S1 --> S1d["align_assemblies_to_reference() :235<br/>minimap2 | samtools sort; samtools index"]

    W --> S2["prepare_augustus_reference()<br/>prepare_alignment.py:304"]
    S2 --> S2a["run_augustus_on_fasta() ×2<br/>make_outputs.py:98<br/>(--gff3=off 和 --gff3=on 各跑一次)"]
    W --> S3["samtools faidx ref  (run_analysis.py:89)"]
    W --> S4["extract_annotations() ×2<br/>prepare_alignment.py:194<br/>RefSeq→mRNA；AUGUSTUS→transcript"]
    W --> S5["count_gff_features() load_reference.py:6<br/>calculate_genome_number() prepare_alignment.py:9"]

    W --> D["(2) calculate_depth_all()<br/>depth_calculation.py:254"]
    D --> D1["calculate_base_depth() :5<br/>bedtools genomecov -d"]
    D --> D2["calculate_average_depth() :30<br/>全部碱基 → mean_depth_gene.txt"]
    D --> D3["create_filter_region_nucleotides() :221"]
    D3 --> D3a["filter_depth_to_bed() :87"]
    D3 --> D3b["merge_nucleotides() :107<br/>bedtools merge -d 2"]
    D3 --> D3c["filter_region_length() :128"]
    D3 --> D3d["filter_region_nucleotides() :188"]
    D --> D4["calculate_average_depth() :30<br/>中等深度碱基 → mean_depth_region.txt"]

    W --> L["load_annotation_refseq() / load_annotation_augustus()<br/>load_reference.py:221/226<br/>→ read_gff / read_gff_augustus → annotation_rank → read_gff_dict"]
    W --> L2["create_ID_dictionary() :169 → csv_to_dict() :201"]

    W --> R["(3) process_data_augustus()  merge_region.py:2<br/>process_merging() :229"]
    R --> R1["filter_candidate() :46"]
    R --> R2["candidate_position_dict() :89"]
    R --> R3["merge_candidate_position() :123"]

    W --> A["(4) analyze_all_candidate_position()<br/>analyze_position.py:633"]
    A --> A1["find_position_seq() :219"]
    A --> A2["filter_up_down_depth() :299"]
    A --> A3["find_candidate_align() :329<br/>→ extract_align_seq() :27 (pysam)<br/>→ find_read_coordinate() :103"]
    A --> A4["find_candidate_involvement() :429"]
    A --> A5["find_up_down_loci() :601<br/>→ find_up_down_loci_one_status() :451<br/>→ filter_up_down_loci() :587"]
    A --> A6["count_aligned_reads() :618"]
    W --> J["save_json / load_json<br/>temp/candidate_data_summary.json"]

    W --> O1["find_region_gene()  make_outputs.py:13"]
    W --> O2["extract_candidates() make_outputs.py:617<br/>→ find_final_candidates() → save_final_candidates()"]
    W --> O3["prepare_statistic_data() sta_summary.py:73"]

    W --> E["extract_sequences() make_outputs.py:642"]
    E --> E1["find_allele_sequence_inbetween() :258<br/>→ extract_region_seq() :203<br/>→ random_select_assembly() (analyze_position.py:373)<br/>→ extract_allele_sequence() :150"]
    E --> E2["annotate_file_path() :131 → AUGUSTUS --gff3=on"]
    E --> E3["extract_reference_allele_augustus() :477<br/>extract_reference_allele_ref() :457"]
    W --> V["run_clinker_visualization()<br/>visualization_clinker.py:4  (clinker -p -i 0.3)"]

    W --> X["(5) extract_sequences_interpro() make_outputs.py:744"]
    X --> X1["check_sequence() :677"]
    X --> X2["extract_sequence_interpro() :291"]
    X --> X3["annotate_file_path() (AUGUSTUS)"]
    X --> X4["copy_sequences() :723"]
    W --> V2["run_clinker_data()<br/>visualization_clinker.py:65 (clinker -o -i 0.01)"]
    W --> I["analysis_interpro() load_clinker_csv.py:783"]
    I --> I1["transform_clinker_results() :92 → load_clinker_csv() :10"]
    I --> I2["extract_all_sequences() :470<br/>→ analyze_clinker_results() :382<br/>→ analyze_ref_gene() :241 → search_ref_gene() :150<br/>→ count_similar_genes() :113 / find_intermediate() :215<br/>→ extract_aminoacid() :314"]
    I --> I3["interpro_all_sequences() :516<br/>→ interpro_annotation() :445 (4 进程并行)"]
    I --> I4["build_region_to_genes() :641"]
    I --> I5["output_annotation_results() :674<br/>→ load_interpro / interpro_data_dict / analyze_annotation"]
```

## 1.4 入口函数

| 入口 | 用法 | 说明 |
|---|---|---|
| `run_analysis.py` `__main__` | `python run_analysis.py --reference_genome GCF_000002655.1 --species aspergillus_fumigatus --augustus_species aspergillus_fumigatus --base_path /path` | 主流程，参数见 `04_run_analysis_parameters.md` |
| `go_annotation.py` `__main__` | `python go_annotation.py --reference_genome … --species …` | GO 背景注释；`base_path` 和 `go.obo` 路径写死在代码里 |
| `a_validate_tool.py` `__main__` | 参数同主流程 | 子抽样验证；输出路径写死 `/lustre/BIF/nobackup/leng010/test/{species}_test` |
| 其余模块的 `__main__` | — | 都是开发时的调试片段，写死 `/lustre/...` 路径，多数已不能运行（见问题清单） |
