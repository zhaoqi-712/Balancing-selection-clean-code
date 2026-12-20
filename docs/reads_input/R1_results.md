# Reads 模式 R1：从 Illumina reads 到候选基因（测试分支）

日期：2026-12-20 · 分支：`claude/project-thread-1utyu2`（不合并 main）

## 1. 结论

- 新的 reads 模式（`input_type: reads`）已经能从每个样本的 Illumina reads 一直跑到“深度异常区域重叠的候选基因”。按你的决定，后面的侧翼/分组检查、clinker 和 InterPro 这次不做。
- **单倍体模拟测试**：用 example 里 11 个组装模拟 30× reads，结果和 assembly 模式**完全一致**：
  - 同样是 2 个候选基因 g46.t1 和 g47.t1（AFUA_3G06160 / AFUA_3G06170，MAT1-2-4 和 MAT1-2），合并成同一个区域 `g46.t1-g47.t1`；
  - 在 g46.t1 上，判为“像参考”（R）的 4 个样本，正好就是 assembly 模式参考组里的那 4 个，其余 7 个为分化（D）。
- **二倍体模拟测试**（人工 F1，把两个组装的 reads 合在一起）：7 个 F1 的基因型全部判对（RR 2 个、RD 3 个、DD 2 个），N 按拷贝数算（14 个拷贝）。
- 云端测试只是为了检查代码是否正确，真实数据（烟曲霉、果蝇）要在你的服务器上跑，用法见第 5 节。

## 2. 流程

| 步骤 | 做什么 | 工具 |
|---|---|---|
| reference | 下载或复制参考基因组和 GFF3 | NCBI datasets / 本地文件 |
| annotate_reference | AUGUSTUS 注释参考（与 assembly 模式相同） | AUGUSTUS |
| reads_qc | 每个样本去接头、修剪低质量碱基 | fastp |
| reads_map | 每个样本**单独**比对，排序，标记重复 | bwa-mem2（或 minimap2 -ax sr）、samtools |
| reads_coverage | 每样本逐碱基深度（MAPQ ≥ 20，不计重复 reads）；求该样本自己的中位深度 D；每个碱基判定“像参考的拷贝数” k；样本质控 | mosdepth |
| reads_presence | 把所有保留样本的 k 加起来，写成和 `genomecov -d` 相同的格式 | – |
| depth | 与 assembly 模式相同：中间窗口 lo·N–hi·N、合并区段、每个基因的平均值 | bedtools |
| reads_candidates | 候选基因、候选区域，以及每个样本在每个候选基因上的基因型 | – |

**每个碱基的拷贝数**：k = round(d / D × 倍性)，最大不超过倍性。单倍体 k 为 0 或 1；二倍体 k 为 0、1（杂合）或 2。这里只是每个样本和**它自己的**中位深度比，样本之间不做标准化，也不做下采样。

**N**：保留样本数 × 倍性（拷贝数）。中位深度 < 10× 或比对率 < 0.5 的样本会被剔除，不计入 N，原因写在 `reads/sample_qc.tsv` 里。

**每样本基因型**：在一个候选基因上，如果某个拷贝数覆盖了该基因 ≥ 80% 的碱基（`reads.call_min_fraction`），就判为对应的基因型：单倍体为 R（像参考）或 D（分化），二倍体为 RR、RD 或 DD；否则判为 mixed（基因只有一部分存在）。

## 3. 测试结果

### 3.1 单倍体（11 个样本，2×150 bp，30×，wgsim 模拟）

| 比较项 | assembly 模式 | reads 模式 |
|---|---|---|
| 逐碱基“深度” | genomecov（覆盖的组装数） | 样本拷贝数之和 |
| 两者完全相同的碱基 | – | 99.19% |
| 相差不超过 1 的碱基 | – | 99.80% |
| 102 个基因的平均值之差 | – | 平均 0.014，最大 0.375 |
| 候选基因 | g46.t1、g47.t1 | g46.t1、g47.t1 |
| 候选区域 | g46.t1-g47.t1 | g46.t1-g47.t1 |
| g46.t1 上的分组 | 参考组 4，分化组 7 | R 4，D 7（样本完全相同） |

g47.t1 在 7 个分化样本里都是 mixed：这 7 个样本大约有 34% 的碱基能比对上、66% 比对不上，说明 MAT1-1 和 MAT1-2 idiomorph 的边界落在这个基因里。这和 assembly 模式里这个基因的平均深度一致（约 4/11）。

各样本中位深度都是 30×（58–60× 的为二倍体），比对率 0.87–0.89。比对率不到 1，是因为模拟 reads 来自比参考窗口更长的组装片段（约 346 kb，参考窗口为 307 kb），多出来的部分比对不上。

### 3.2 二倍体（7 个人工 F1，每个约 60×）

| F1 | 亲本（example 中的组装） | 预期 | g46.t1 判定 |
|---|---|---|---|
| RR_1, RR_2 | 两个参考型 | RR | RR, RR |
| RD_1, RD_2, RD_3 | 一个分化型 + 一个参考型 | RD | RD, RD, RD |
| DD_1, DD_2 | 两个分化型 | DD | DD, DD |

N = 14 个拷贝，窗口为 2.8–11.2；g46.t1 的平均拷贝数为 7.0（2×2 + 3×1），g47.t1 为 7.0。两个基因都是候选，和单倍体的结果一致。

### 3.3 单元测试

新增 `tests/unit/test_reads.py`（7 个测试：拷贝数取整、中位深度、状态文件、跨样本求和、基因型判定、样本表检查、配置检查、N 的计算）。全部 179 个单元测试通过，ruff 检查通过。原有的 assembly 模式代码只改了三处：`run_pipeline` 按 `input_type` 选择步骤列表；配置里加了 `input_type` 和 `reads` 两项；`assembly_list` 为空时不再出错。默认的 `input_type: assemblies` 下行为不变。

## 4. 需要注意的地方

- **“ambiguous” 碱基比例**（`sample_qc.tsv` 中的 `fraction_ambiguous`）：指深度离整数拷贝较远的碱基。在 30× 单倍体中约为 5%，60× 二倍体中约为 13–18%。这主要是测序深度的随机波动，在基因层面取平均后影响不大，现在只作为质控指标。深度越低，这个比例越高。
- **fastp 的 `--detect_adapter_for_pe`**：每个样本有约 20 秒的固定开销，小数据上看起来慢，真实数据上可以忽略。
- **果蝇的内存**：depth 步骤会把逐碱基表整个读进内存（assembly 模式也是这样）。果蝇基因组 140 Mb，建议申请 64 GB。
- **果蝇的 RefSeq 注释**：已确认 dm6（GCF_000001215.4）的 mRNA 都带 `locus_tag`（30,802 条），可以直接用默认设置；AUGUSTUS 物种名用 `fly`。
- **重复序列**：MAPQ < 20 的 reads 不计入，所以多拷贝区域会表现为“无覆盖”，可能产生假候选。果蝇转座子多，这一点要特别留意。

## 5. 在服务器上怎么跑

1. 建环境（只需一次）：`micromamba create -f envs/reads.yml`（fastp、bwa-mem2、mosdepth、sra-tools 等），和现有的 balsel-legacy、balsel-augustus 一起使用。
2. 下载 reads：写一个 `runs.tsv`（两列：`sample`、`run`，一个样本可以有多个 SRA run），然后运行
   `bash scripts/reads/download_sra.sh runs.tsv <输出目录> 8`，会生成 `samples.tsv`。
3. 果蝇人工 F1：写一个 `pairs.tsv`（三列：`f1`、`parent1`、`parent2`），然后运行
   `bash scripts/reads/make_f1.sh pairs.tsv <亲本 samples.tsv> <F1 输出目录>`。
4. 修改配置模板 `config/aspergillus_fumigatus_reads.yml` 或 `config/drosophila_melanogaster_reads.yml` 里的 `base_path` 和 `reads.samples`。
5. 提交：`sbatch -o logs/%x_%j.out scripts/pegasus/run_balsel_reads.slurm config/aspergillus_fumigatus_reads.yml`
6. 结果在 `<base_path>/<species>/results/` 下：
   - `*_reads_candidate_genes.tsv`：候选基因（含平均拷贝数、N、重叠的 RefSeq 基因）
   - `*_reads_candidate_regions.tsv`：候选区域
   - `*_reads_sample_calls.tsv`：每个基因 × 每个样本的平均深度、各拷贝数比例、基因型
   - `*_reads_call_counts.tsv`：每个基因各基因型的样本数
   - `reads/sample_qc.tsv`：每个样本的比对率、中位深度、拷贝数比例，以及被剔除的原因

想先在服务器上做一次快速测试，可以运行 `python example/build/make_example.py`，再运行 `bash scripts/reads/simulate_example_reads.sh <目录>`，然后把 `reads.samples` 指向生成的 `samples.tsv`、参考指向 `example/reference/`。整个过程几分钟就能跑完，结果应与第 3.1 节相同。

## 6. 下一步

- 你在服务器上跑烟曲霉和果蝇的真实数据。需要的话，我可以先从 phase 4 菌株里整理一份“同时有组装和 SRA reads”的烟曲霉 run 列表，以及一组 DGRP 近交系的配对方案。
- 看完真实数据的候选基因后，再决定侧翼/分组检查和后续表征怎么做。
