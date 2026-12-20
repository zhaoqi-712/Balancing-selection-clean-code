# Reads 模式的真实测试数据：烟曲霉与果蝇

日期：2026-12-20 · 分支：`claude/project-thread-1utyu2`

所有 run 编号都是从 NCBI SRA 的元数据里查到的（E-utilities 的 runinfo），文件都放在 `data/reads/` 下。

## 1. 烟曲霉（单倍体）：31 个菌株

**怎么选的**：从 phase 4 的 n100 列表里，挑出 BioSample 下挂有 Illumina WGS run 的组装。100 个里只有 31 个符合，其中 21 个在 n50 列表里。剩下 69 个查不到 reads，原因如下：
- PRJNA833221（40 个组装）和 PRJNA1482980（18 个）在 SRA 里没有任何 run，这两个项目只提交了组装；
- 其余是只有 Nanopore 数据的。

**为什么只用这 31 个**：它们同时有组装和 reads，所以可以在**同一批菌株**上分别跑 assembly 模式和 reads 模式，直接比较候选基因。这是检验 reads 模式最干净的办法。样本 ID 直接用组装编号，两边的结果可以一一对上。

| 样本（组装） | 菌株 | BioProject | 在 n50 中 | SRA run | 深度（×） | 类型 |
|---|---|---|---|---|---:|---|
| GCA_000002655.1 | Af293 | PRJNA131 | 是 | SRR068952 | 56.5 | 单端 |
| GCA_001599455.1 | JCM 10253 | PRJDB3633 | 是 | DRR032500,DRR032624 | 240.9 | 双端 |
| GCA_001715275.2 | LMB-35Aa | PRJNA298653 | 是 | SRR2954803 | 94.8 | 双端 |
| GCA_025118165.1 | IP_24 | PRJNA825395 | 是 | SRR16944307 | 143.9 | 双端 |
| GCA_025201645.1 | IP_23 | PRJNA825394 | 是 | SRR16944308 | 172.4 | 双端 |
| GCA_028752175.1 | Afir974 | PRJNA768288 | 是 | SRR17574065 | 72.4 | 双端 |
| GCA_029618165.1 | M.20.0011028 | PRJNA787571 | 是 | SRR17181030 | 452.6 | 双端 |
| GCA_029618175.1 | M.20.0011027 | PRJNA787571 | 是 | SRR17181022 | 384.7 | 双端 |
| GCA_029618185.1 | 0030661546 AFU 25/06 | PRJNA787571 | 是 | SRR17181032 | 371.6 | 双端 |
| GCA_029618195.1 | 5.1TA | PRJNA787571 | 是 | SRR17181024 | 387.4 | 双端 |
| GCA_029618205.1 | 070 01-70-BAL-1 | PRJNA787571 | 是 | SRR17181023 | 414.5 | 双端 |
| GCA_029618255.1 | 0040668669 AFU 30/06 | PRJNA787571 | 是 | SRR17181026 | 342.8 | 双端 |
| GCA_029618285.1 | 0040679185 AFU 30/06 | PRJNA787571 | 是 | SRR17181028 | 358.1 | 双端 |
| GCA_040142845.1 | ATCC 42202 | PRJNA1078816 | 是 | SRR28035764 | 204.9 | 双端 |
| GCA_040142855.1 | 47-10 | PRJNA1078800 | 是 | SRR28035001 | 191.8 | 双端 |
| GCA_040142865.1 | 47-4 | PRJNA1078810 | 是 | SRR28035401 | 242.9 | 双端 |
| GCA_040142885.1 | ATCC 13073 | PRJNA1078813 | 是 | SRR28035697 | 224.0 | 双端 |
| GCA_040142945.1 | B5233 | PRJNA1078823 | 是 | SRR28036165 | 147.0 | 双端 |
| GCA_040142955.1 | ATCC 46645 | PRJNA1078818 | 是 | SRR42241159 | 41.1 | 双端 |
| GCA_040142975.1 | H237 | PRJNA1078831 | 是 | SRR28036205 | 216.9 | 双端 |
| GCA_040167805.1 | D141 | PRJNA1078828 | 是 | SRR28036198 | 186.9 | 双端 |
| GCA_015586125.1 | IF1SW-F4 | PRJNA659567 | 否 | SRR12825367 | 89.8 | 双端 |
| GCA_018804105.1 | ICMP_23421 | PRJNA726267 | 否 | SRR14364154 | 80.4 | 双端 |
| GCA_020499675.1 | NRZ-2016-141 | PRJNA697844 | 否 | SRR13579304 | 69.4 | 双端 |
| GCA_020500455.1 | NRZ-2017-101 | PRJNA697844 | 否 | SRR13579329 | 69.0 | 双端 |
| GCA_020500645.1 | NRZ-2017-346 | PRJNA697844 | 否 | SRR13579341 | 71.9 | 双端 |
| GCA_020500655.1 | NRZ-2017-322 | PRJNA697844 | 否 | SRR13579342 | 64.0 | 双端 |
| GCA_029618225.1 | 0040673067 AFU 30/06 | PRJNA787571 | 否 | SRR17181025 | 397.7 | 双端 |
| GCA_029618275.1 | 0040675686 AFU 30/06 | PRJNA787571 | 否 | SRR17181027 | 395.7 | 双端 |
| GCA_029618305.1 | 0040676010 AFU 30/06 | PRJNA787571 | 否 | SRR17181029 | 345.3 | 双端 |
| GCA_029618335.1 | 0040676907 AFU 25/06 | PRJNA787571 | 否 | SRR17181031 | 405.5 | 双端 |

深度按 29.4 Mb 基因组估算，合计约 6937×（约 204 Gb 碱基，下载的 fastq.gz 大约 100 GB）。

需要注意：
- **Af293（GCA_000002655.1）** 是参考菌株本身，数据是 2010 年的 GA II 单端 100 bp。它在所有位点都应判为 R，可以当阳性对照。代码支持单端数据。
- **PRJNA787571 的 7 个菌株**深度约 350–450×，比对时间会是其他样本的 5–10 倍。按你的决定不做下采样；如果只是嫌慢，可以只下载其中一部分 reads（例如用 `fastq-dump -X` 限制条数），不影响判定（判定用的是每个样本自己的中位深度）。
- **样本偏少**：31 个样本时，0.2–0.8 的窗口对应 6.2–24.8 个样本，噪音会比 N = 50 大。所以对比的重点是“reads 模式和 assembly 模式在同样 31 个菌株上是否一致”，6 个已知位点的检出情况作为参考。

**文件**：
- `data/reads/aspergillus_fumigatus_runs.tsv`：下载脚本的输入（sample、run）
- `data/reads/aspergillus_fumigatus_strains.tsv`：上表的完整信息
- `data/accessions/aspergillus_fumigatus_reads31.txt`：同样 31 个组装，给 assembly 模式用
- `config/aspergillus_fumigatus_reads.yml`：reads 模式配置
- `config/aspergillus_fumigatus_reads31_assemblies.yml`：assembly 模式配置（对照，InterPro 关闭）

## 2. 果蝇（二倍体）：24 个 DGRP 近交系 → 12 个人工 F1

**来源**：DGRP（BioProject PRJNA36679）。从 204 个有 Illumina 双端 WGS 的品系里，先筛选读长 ≥ 2×100 bp、深度 50–80× 的（共 30 个），再用种子 42 随机抽 24 个，两两随机配成 12 个 F1。限制深度范围，是为了让 F1 里两个单倍型的 reads 量接近。

| F1 | 亲本 1 | 亲本 2 | 亲本 1 的 reads 比例 |
|---|---|---|---:|
| F1_801x850 | DGRP-801（70.5×） | DGRP-850（62.2×） | 0.53 |
| F1_361x802 | DGRP-361（60.9×） | DGRP-802（78.3×） | 0.44 |
| F1_355x913 | DGRP-355（61.0×） | DGRP-913（61.8×） | 0.50 |
| F1_32x596 | DGRP-32（78.7×） | DGRP-596（53.3×） | 0.60 |
| F1_100x395 | DGRP-100（78.0×） | DGRP-395（62.9×） | 0.55 |
| F1_48x109 | DGRP-48（52.2×） | DGRP-109（69.7×） | 0.43 |
| F1_229x528 | DGRP-229（78.7×） | DGRP-528（51.5×） | 0.60 |
| F1_189x373 | DGRP-189（56.5×） | DGRP-373（67.8×） | 0.45 |
| F1_31x348 | DGRP-31（68.7×） | DGRP-348（70.1×） | 0.49 |
| F1_319x505 | DGRP-319（63.1×） | DGRP-505（63.7×） | 0.50 |
| F1_409x627 | DGRP-409（62.0×） | DGRP-627（73.5×） | 0.46 |
| F1_843x900 | DGRP-843（61.3×） | DGRP-900（78.6×） | 0.44 |

亲本 1 的 reads 比例在 0.4–0.6 之间。杂合位点的相对深度大约是 0.4–0.6 倍中位深度，乘以 2 后取整仍为 1 个拷贝，所以判定不受影响。

**真值怎么来**：把 24 个亲本系**单独**按单倍体跑一遍（`config/drosophila_melanogaster_parents_reads.yml`，近交系基本是纯合的）。每个 F1 的预期基因型，就是两个亲本判定的组合（R+R = RR，R+D = RD，D+D = DD）。然后和 F1 按二倍体跑的结果（`config/drosophila_melanogaster_reads.yml`）比较。

需要注意：
- **数据比较老**：2010–2012 年的 GA II/IIx 和 HiSeq 2000，读长 2×100–125 bp。
- **残留杂合**：DGRP 品系并不完全纯合，有些品系带着倒位等残留杂合区段。亲本按单倍体跑时，这些区段会表现为 ambiguous 或 mixed，比较时应把它们排除。
- **性染色体**：如果测序样本里混有雄蝇，X 染色体的深度会低于常染色体，可能被误判为缺一个拷贝。所以先看 X 和常染色体的中位深度是否接近，再解读 X 上的候选。
- **转座子**：果蝇转座子的存在/缺失多态非常多，会产生大量中间频率的候选，这是预期之中的，不是程序错误。
- **数据量**：24 个品系合计约 1585×，约 222 Gb 碱基。F1 是把两个亲本的文件拼接成新文件，所以要再占一份同样大的空间；跑完后可以删掉。

**文件**：
- `data/reads/drosophila_melanogaster_runs.tsv`：24 个品系的 run
- `data/reads/drosophila_melanogaster_lines.tsv`：品系信息（深度、读长、机型）
- `data/reads/drosophila_melanogaster_f1_pairs.tsv`：F1 配对，`make_f1.sh` 的输入
- `config/drosophila_melanogaster_parents_reads.yml`、`config/drosophila_melanogaster_reads.yml`

## 3. 在服务器上的顺序

```bash
# 0. 环境（一次）
micromamba create -f envs/reads.yml
# 1. 烟曲霉
bash scripts/reads/download_sra.sh data/reads/aspergillus_fumigatus_runs.tsv /scratch/martinlab/zhaoqi/reads/aspergillus_fumigatus 8
sbatch -o logs/%x_%j.out scripts/pegasus/run_balsel_reads.slurm config/aspergillus_fumigatus_reads.yml
sbatch -o logs/%x_%j.out scripts/pegasus/run_balsel.slurm config/aspergillus_fumigatus_reads31_assemblies.yml --to-step tables
# 2. 果蝇
bash scripts/reads/download_sra.sh data/reads/drosophila_melanogaster_runs.tsv /scratch/martinlab/zhaoqi/reads/drosophila_melanogaster/lines 8
bash scripts/reads/make_f1.sh data/reads/drosophila_melanogaster_f1_pairs.tsv \
    /scratch/martinlab/zhaoqi/reads/drosophila_melanogaster/lines/samples.tsv /scratch/martinlab/zhaoqi/reads/drosophila_melanogaster/f1
sbatch -o logs/%x_%j.out scripts/pegasus/run_balsel_reads.slurm config/drosophila_melanogaster_parents_reads.yml
sbatch -o logs/%x_%j.out scripts/pegasus/run_balsel_reads.slurm config/drosophila_melanogaster_reads.yml
```

下载需要在能上网的节点上跑（例如登录节点或数据传输节点；之前有一个 `check_compute_internet.slurm` 可以检查计算节点能不能联网）。配置里的路径是按你之前在 Pegasus 上的目录写的，如果不对请改一下。跑完后把 `results/` 和 `reads/sample_qc.tsv` 发给我，我来做两种模式的对比。
