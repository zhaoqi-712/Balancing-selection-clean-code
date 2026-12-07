# 4. `run_analysis.py` 参数说明

定义位置：`run_analysis.py:290-346`。本表来自读代码 [代码]；示例值来自原仓库 `not_used/2_aspergillus_fumigatus.py` 旧启动脚本。命令行只暴露 9 个参数；所有数值阈值（见 `03_pipeline_logic.md` §3.0）都写死在 `run_whole_analysis()` 里，不能从命令行修改。

## 4.1 命令行参数

| 参数 | 必填 | 默认值 | 含义 | 示例值（A. fumigatus） |
|---|---|---|---|---|
| `--reference_genome` | 是 | — | 参考基因组 accession。必须是 **RefSeq GCF**，因为需要 RefSeq GFF 里的 `locus_tag`、`protein_id`。同时用于拼出参考文件名 | `GCF_000002655.1`（来自 `not_used/2_aspergillus_fumigatus.py:9` 的旧启动脚本；[推测] 即 Af293 / ASM265v1，阶段 2 用 NCBI 核实） |
| `--species` | 是 | — | 物种名，用于目录名 `{base_path}/{species}/`、assembly 列表文件名 `genome_accessions/{species}.txt`、BAM 名和结果文件名 | `aspergillus_fumigatus` |
| `--augustus_species` | 是 | — | AUGUSTUS 的 `--species` 训练集名（`augustus --species=help` 可列出） | `aspergillus_fumigatus`（旧启动脚本中的值；[推测] AUGUSTUS 自带此训练集，阶段 2 核实） |
| `--type_annotation_ref` | 否 | `mRNA` | RefSeq GFF 第 3 列中当作“基因”的类型 | `mRNA` |
| `--type_annotation_augustus` | 否 | `transcript` | AUGUSTUS GFF 第 3 列中当作“基因”的类型 | `transcript` |
| `--ID_ref_label` | 否 | `locus_tag` | RefSeq GFF 属性列中作为基因 ID 的键 | `locus_tag`（得到 `AFUA_1G00100`） |
| `--ID_augustus_label` | 否 | `gene_id` | AUGUSTUS GFF 中 ID 的键。**实际上没有效果**：`read_gff_augustus()` 直接把整个属性列当 ID（`load_reference.py:126`） | `gene_id` |
| `--key_words` | 否 | `None` | 过滤 GFF 行时必须同时出现的关键字（对 RefSeq 和 AUGUSTUS 两个 GFF 都生效） | 不填；或 `protein_coding` |
| `--base_path` | 是 | — | 工作根目录。需事先放好 `{base_path}/genome_accessions/{species}.txt` | `/scratch/martinlab/zhaoqi/balancing_selection/test`（阶段 2 的测试目录） |

## 4.2 必须事先准备的输入

| 文件 | 内容 |
|---|---|
| `{base_path}/genome_accessions/{species}.txt` | 每行一个 assembly accession（`GCA_…` 或 `GCF_…`），不要有表头。行数即 N，决定所有深度阈值 |

## 4.3 运行示例

```bash
python run_analysis.py \
  --reference_genome GCF_000002655.1 \
  --species aspergillus_fumigatus \
  --augustus_species aspergillus_fumigatus \
  --base_path /scratch/martinlab/zhaoqi/balancing_selection/test
```

## 4.4 隐含参数（写死在函数体内，阶段 3 建议移入 YAML 配置）

| 名称 | 值 | 位置 |
|---|---|---|
| `up_num` / `down_num` | 5 / 5 | `run_analysis.py:106-107` |
| `assembly_num` / `assembly_num_interpro` | 7 / 15 | `:108-109` |
| `lower_limit` / `upper_limit` | 0.2N / 0.8N | `:112-113` |
| `minimal_alignment` | 0.3N | `:117` |
| `extend` | 5000 | `:120` |
| `min_length_gene` | 300 | `:121` |
| `min_length_region` | 200 | `:124` |
| `base_interval` | "2" | `:125` |
| `min_overlap` | 100 | `:126` |
| `identity_visualization` | "0.3" | `:128` |
| `high_threshold` / `basic_threshold` / `ratio_threhold` | 0.85 / 0.4 / 0.6 | `:267-271` |
| clinker 数据导出 identity | "0.01" | `:283` |
| 区间长度差上限 | 250% | `analyze_position.py:606,609` |
| 比对长度下限 | 0.9 × 参考长度 | `analyze_position.py:86` |
| 锚点最多尝试基因数 | 4 | `load_clinker_csv.py:185` |
| InterProScan 并行数 | 4 | `load_clinker_csv.py:528` |
| `transfer_id`、`low_threshold` | True、0.6 | `:122`、`:269`（未使用） |
