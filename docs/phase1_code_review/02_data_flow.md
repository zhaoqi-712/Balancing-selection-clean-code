# 2. 数据流图

约定：`B = {base_path}`，`M = {base_path}/{species}`，`REF = {reference_genome}`（如 `GCF_000002655.1`），`N` = assembly 列表里的非空行数。
所有路径都由 `run_analysis.py:56-72` 和后续各处的 f-string 拼出来，没有配置文件。

文件名、目录和由 Python 代码写出的文件内容都来自读代码 [代码]。由外部工具写出的文件（AUGUSTUS 的 GFF/GFF3、clinker `-o` 的文本表、InterProScan TSV）的格式是我根据解析它们的代码反推的 **[推测]**，阶段 2 会对照实际输出核实。

## 2.1 总览

```mermaid
flowchart TD
    classDef input fill:#e3f2fd,stroke:#1565c0
    classDef out fill:#e8f5e9,stroke:#2e7d32
    classDef tool fill:#fff3e0,stroke:#ef6c00

    IN1["B/genome_accessions/{species}.txt<br/>手工准备：每行一个 GCA/GCF accession"]:::input
    IN2["--reference_genome REF<br/>(RefSeq GCF accession)"]:::input

    IN1 --> DL1(["datasets download genome"]):::tool
    DL1 --> FA["M/genome_assemblies/{acc}_{acc}_{asm}_genomic.fna<br/>FASTA；序列名被改成 '{acc}_{acc}_{asm}_' + 原名"]
    IN2 --> DL2(["datasets download genome --include genome,gff3"]):::tool
    DL2 --> RFA["M/reference_genome/REF_genomic.fna"]
    DL2 --> RGFF["M/reference_genome/REF_genomic.gff<br/>RefSeq GFF3"]

    FA --> MM(["minimap2 -ax asm5 --secondary=no<br/>| samtools view -bS | samtools sort<br/>samtools index"]):::tool
    RFA --> MM
    MM --> BAM["M/alignment/alignment_{species}.sorted.bam (+.bai)<br/>每条 'read' = assembly 的一条 contig/片段"]

    RFA --> AUG(["augustus --species=X<br/>--gff3=off 一次，--gff3=on 一次"]):::tool
    AUG --> AGFF["M/reference_genome/REF_genomic_AUGUSTUS.gff<br/>(GTF 风格，transcript 行属性列 = 'g123.t1')"]
    AUG --> AGFF3["M/reference_genome/REF_genomic_AUGUSTUS.gff3<br/>(含注释行里的蛋白序列)"]
    RFA --> FAI(["samtools faidx"]):::tool --> RFAI["REF_genomic.fna.fai"]

    RGFF --> F1["REF_genomic_mRNA.gff<br/>只保留第 3 列 = mRNA"]
    AGFF --> F2["REF_genomic_AUGUSTUS_transcript.gff<br/>只保留第 3 列 = transcript"]
    RGFF --> IDD["M/reference_genome/REF_id_dict.csv<br/>protein_id, gene_id(locus_tag), mrna_id"]

    BAM --> GC(["bedtools genomecov -ibam -d"]):::tool
    GC --> BD["M/depth_calculation/tmp/single_nucleotides_depth.txt<br/>chrom  pos(1-based)  depth   —— 每个碱基一行"]

    BD --> FN["tmp/filtered_nucleotides.bed<br/>0.2N ≤ depth ≤ 0.8N 的碱基 (BED)"]
    FN --> BM(["bedtools merge -d 2"]):::tool --> MG["tmp/merged_genomic_region.bed"]
    MG --> FG["tmp/filtered_genomic_region.bed<br/>chrom start end len ，len > 200"]
    FG --> FRN["tmp/filtered_region_nucleotides.txt<br/>落在上述区域内的碱基深度（同 BD 格式）"]
    BD --> FRN

    BD --> MDG["M/depth_calculation/mean_depth_gene.txt<br/>F2 的 9 列 + 平均深度 + 覆盖碱基数<br/>（全部碱基）"]
    F2 --> MDG
    FRN --> MDR["M/depth_calculation/mean_depth_region.txt<br/>同格式，但只用中等深度碱基<br/>→ 第 11 列 = 基因与候选区重叠的碱基数"]
    F2 --> MDR

    MDR --> CM["内存：candidate_data（候选基因）<br/>candidate_merge（合并后的候选区域）"]
    F2 --> CM
    CM --> AP(["pysam 查询 BAM：<br/>候选区 + 上下游各 5 个 AUGUSTUS 基因"]):::tool
    BAM --> AP
    MDG --> AP
    IN1 --> AP
    AP --> JS["M/temp/candidate_data_summary.json<br/>每个通过筛选的候选区：位置、上下游基因、<br/>ref/diver 组每个 assembly 的锚点坐标"]

    JS --> RGC["M/results/genomic_region_genes.csv<br/>区域 → 重叠的 RefSeq/AUGUSTUS 基因"]:::out
    JS --> CG["M/go_analysis/all_candidate_genes.txt<br/>候选 RefSeq locus_tag 列表"]:::out
    JS --> XL["M/results/{species}_final_candidates.xlsx<br/>每个候选基因一行：区域、RefSeq 基因/蛋白、深度、深度比例"]:::out
    F1 --> RGC
    IDD --> XL
    RFAI --> XL

    BD --> ST["M/statistics_data/<br/>depth_hist.csv, filtered_gene_depth.csv,<br/>all_gene_depth.csv + 拷贝 XL / RGC / CG"]:::out
    MDR --> ST
    MDG --> ST

    JS --> EX["M/extract_sequences/clinker_visualization/{region}/<br/>{region}__{acc}__{contig}__{s}-{e}__ref_allele|diver_allele.fa (+ AUGUSTUS .gff3)<br/>{region}__REF__{chr}__{s}-{e}__ref_AUGUSTUS.fa/.gff3<br/>{region}__REF__{chr}__{s}-{e}__ref_RefSeq.fa/.gff3"]
    FA --> EX
    RFA --> EX
    AGFF3 --> EX
    RGFF --> EX
    EX --> CL1(["clinker --force *.gff3 -p -i 0.3"]):::tool --> HTML["M/results/clinker_results/{region}_plot.html"]:::out

    EX --> EX2["M/extract_sequences/clinker_interpro/{region}/<br/>再随机加最多 8 个 assembly / 组 + 拷贝上面全部文件"]
    FA --> EX2
    EX2 --> CL2(["clinker --force *.gff3 -o -i 0.01"]):::tool --> CT["M/interpro_analysis/clinker_comparison/{region}_data.txt<br/>两两基因比对表 (Query Target Identity Similarity)"]
    CT --> TR["M/interpro_analysis/transformed_clinker_data/{region}_data_transformed.csv"]
    TR --> PR["M/extract_sequences/clinker_visualization/protein_extraction/{region}_protein.fasta<br/>锚点之间基因的蛋白序列（来自 AUGUSTUS gff3 注释行）"]
    EX2 --> PR
    PR --> IPS(["interproscan.sh -f tsv -t p --goterms -appl Pfam"]):::tool
    IPS --> IPT["…/protein_extraction/interpro_annotation/{region}_protein.tsv"]
    IPT --> FIN["M/results/interpro_annotation.xlsx<br/>区域 × 等位类型 × Pfam 结构域组合 → assembly 列表与数量"]:::out
    XL --> FIN
```

## 2.2 中间文件明细

| # | 文件（相对 `M/`） | 格式 | 内容 | 产生位置 |
|---|---|---|---|---|
| 0 | `B/genome_accessions/{species}.txt` | txt | 每行一个 assembly accession，**需手工准备** | 输入 |
| 1 | `genome_assemblies/{acc}_{原文件名}` | FASTA | assembly 序列；序列名前加 `{acc}_{acc}_{asm}_` 前缀，以便从 BAM 的 read 名反推来源 assembly | `prepare_alignment.py:14,77` |
| 2 | `reference_genome/REF_genomic.fna` / `.gff` | FASTA / GFF3 | 参考基因组和 RefSeq 注释 | `prepare_alignment.py:120` |
| 3 | `reference_genome/REF_genomic_AUGUSTUS.gff` / `.gff3` | AUGUSTUS GTF 风格 / GFF3 | 用 AUGUSTUS 对参考基因组重新做的注释。后续“基因”都指这里的 transcript（`g123.t1`） | `make_outputs.py:98` |
| 4 | `reference_genome/REF_genomic_mRNA.gff`，`…_AUGUSTUS_transcript.gff` | GFF | 只留 mRNA / transcript 行 | `prepare_alignment.py:194` |
| 5 | `reference_genome/REF_id_dict.csv` | CSV | `protein_id, gene_id, mrna_id`，来自 RefSeq CDS 行 | `load_reference.py:169` |
| 6 | `alignment/alignment_{species}.sorted.bam` | BAM | 所有 assembly 对参考的全基因组比对 | `prepare_alignment.py:235` |
| 7 | `depth_calculation/tmp/single_nucleotides_depth.txt` | TSV 3 列 | 每个参考碱基被多少条比对覆盖 ≈ 多少个 assembly 有这段序列 | `depth_calculation.py:5` |
| 8 | `depth_calculation/tmp/filtered_nucleotides.bed` | BED | 深度在 `[0.2N, 0.8N]` 的单碱基 | `depth_calculation.py:87` |
| 9 | `depth_calculation/tmp/merged_genomic_region.bed` | BED | 间隔 ≤2 bp 的碱基合并为区间 | `depth_calculation.py:107` |
| 10 | `depth_calculation/tmp/filtered_genomic_region.bed` | BED+长度 | 长度 > 200 的区间 | `depth_calculation.py:128` |
| 11 | `depth_calculation/tmp/filtered_region_nucleotides.txt` | TSV 3 列 | #7 中落在 #10 区间里的碱基 | `depth_calculation.py:188` |
| 12 | `depth_calculation/mean_depth_gene.txt` | GFF 9 列 + depth + bases | 每个 AUGUSTUS transcript 的平均深度（全部碱基） | `depth_calculation.py:30` |
| 13 | `depth_calculation/mean_depth_region.txt` | 同上 | 每个 transcript 内“中等深度碱基”的平均深度和个数 | `depth_calculation.py:30` |
| 14 | `temp/candidate_data_summary.json` | JSON | 通过全部筛选的候选区域：`region_name`、`position_info`（候选区坐标 + 上下游基因列表）、`up_down_loci`（ref/diver 两组每个 assembly 的锚点基因、contig、坐标、方向、区间长度差） | `run_analysis.py:203` |
| 15 | `results/genomic_region_genes.csv` | CSV | 区域 → RefSeq 基因与 AUGUSTUS 基因 | `make_outputs.py:13` |
| 16 | `go_analysis/all_candidate_genes.txt` | txt | 全部候选 RefSeq locus_tag（去重） | `make_outputs.py:13` |
| 17 | `results/{species}_final_candidates.xlsx` | Excel | **候选区域主表**：每个候选 AUGUSTUS 基因一行，含所属区域、RefSeq 基因/蛋白 ID、染色体长度、坐标、长度、平均深度、深度占比 | `make_outputs.py:617` |
| 18 | `statistics_data/*` | CSV | 深度直方图、基因深度表（带 depth_percentage），以及 #15-17 的拷贝 | `sta_summary.py:73` |
| 19 | `extract_sequences/clinker_visualization/{region}/*.fa, *.gff3` | FASTA + GFF3 | 每区域：≤7 个 ref 组 assembly、≤7 个 diver 组 assembly 的锚点间序列（两侧各加 5 kb），加参考基因组的同一段（AUGUSTUS 和 RefSeq 注释各一份） | `make_outputs.py:642` |
| 20 | `results/clinker_results/{region}_plot.html` | HTML | **clinker 可视化结果** | `visualization_clinker.py:4` |
| 21 | `extract_sequences/clinker_interpro/{region}/*` | 同 #19 | #19 + 每组再加最多 8 个 assembly（共 ≤15） | `make_outputs.py:744` |
| 22 | `interpro_analysis/clinker_comparison/{region}_data.txt` | clinker 文本表 | 所有序列两两之间的基因比对（identity, similarity） | `visualization_clinker.py:65` |
| 23 | `interpro_analysis/transformed_clinker_data/{region}_data_transformed.csv` | CSV | #22 展平成长表，每对比对正反两行 | `load_clinker_csv.py:10` |
| 24 | `…/protein_extraction/{region}_protein.fasta` | FASTA | 每个 assembly 在保守锚点之间的基因蛋白序列 | `load_clinker_csv.py:314` |
| 25 | `…/protein_extraction/interpro_annotation/{region}_protein.tsv` | InterProScan TSV | Pfam 结构域 + GO | `load_clinker_csv.py:445` |
| 26 | `results/interpro_annotation.xlsx` | Excel | **最终的 idiomorph 注释表**：按 区域 / ref-or-diver / 结构域组合 分组的 assembly 列表 | `load_clinker_csv.py:674` |

注意 `run_analysis.py:72` 定义的 `filtered_region_nucleotides = M/depth_calculation/filtered_region_nucleotides.txt` 从未被使用，真正的文件在 `tmp/` 下（#11）。

## 2.3 最终输出

| 你要的结果 | 文件 |
|---|---|
| 候选区域表 | `results/{species}_final_candidates.xlsx`（逐基因），`results/genomic_region_genes.csv`（逐区域） |
| clinker 结果 | `results/clinker_results/{region}_plot.html`（可视化），`interpro_analysis/clinker_comparison/{region}_data.txt`（比对数值） |
| idiomorph 功能注释 | `results/interpro_annotation.xlsx` |
