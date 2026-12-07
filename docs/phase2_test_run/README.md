# Phase 2: test run of the original pipeline (10 genomes)

Status: **in progress**. This file becomes the phase 2 report once the run finishes.

## Goal

Run the thesis code (`legacy/input_merged_region/`) on Pegasus with 10 *Aspergillus fumigatus* assemblies against the
Af293 RefSeq reference, fix only what blocks the run, log every bug (`bug_log.md`), and save the outputs as the
baseline for phase 3.

## Code that is run

`legacy/input_merged_region/` = original commit `f7ffb5a` plus the changes listed in `legacy/README.md`:
fixed random seed (D3), B1 and B2 fixes (D4). Regression tests: `tests/legacy/`.

A second run of the same assemblies with the seed fix only (no B1/B2 fixes) measures how much B1 and B2 change the
results. It reuses the AUGUSTUS annotation of the reference, so it is much shorter.

## Inputs

| Item | Value | Status |
|---|---|---|
| Reference | `GCF_000002655.1` (from the old launcher `not_used/2_aspergillus_fumigatus.py:9`) | **verified**: Af293, ASM265v1, 29,384,958 bp, chromosomes `NC_007194.1`–`NC_007201.1` |
| AUGUSTUS species | `aspergillus_fumigatus` | **verified**: present in AUGUSTUS 3.5.0 config |
| Assemblies | 10 test strains chosen by `scripts/select_assemblies.py`, plus Af293's GenBank copy `GCA_000002655.1` (Eric's decision), so **N = 11**; list in `data/accessions/aspergillus_fumigatus_test10.txt` | **done**, see [`assembly_selection.md`](assembly_selection.md) |
| Seed | 42, `PYTHONHASHSEED=0` | set |

Selection rules (`scripts/select_assemblies.py`): drop the reference strain Af293; drop NCBI-atypical assemblies,
failed ANI checks, total length outside 26–33 Mb, CheckM completeness <90%; one assembly per strain (GenBank first);
rank by assembly level, then contig N50.

## Pegasus (checked 2026-12-06)

- Rocky Linux 8.10; SLURM account `martinlab`, QOS `normal`.
- Partitions: `cpu` (default, 14 days, 153 nodes, ≥8 CPUs and ≥96 GB per node, mixed CPU types), `nano` (30 min),
  `gpu`, `superChip`, `viz`, `deus`. No `MaxMemPerNode`; default 4,000 MB per CPU.
- `/scratch` and `/CCAS/home` are the same GPFS file system (2.0 PB, 306 TB free, no user quota). The motd says scratch
  is not for archiving.
- Compute nodes reach NCBI and EBI (test job on `nano`), so the pipeline can download inside the job.
- micromamba 2.10.0 at `~/.local/bin/micromamba`.

## Environment

- micromamba root: `/CCAS/home/g40849218/micromamba`
- `envs/legacy.yml` (Python 3.13, pandas, pysam, Biopython, minimap2, samtools, bedtools, clinker, NCBI datasets,
  OpenJDK 11) and `envs/augustus.yml`; solved versions are exported to `envs/*.lock.yml`.
- Solved versions (balsel-legacy): Python 3.13.18, pandas 3.1.2, numpy 2.5.5, pysam 0.24.1 (htslib 1.25),
  Biopython 1.88, openpyxl 3.1.5, minimap2 2.31, samtools 1.25, bedtools 2.31.1, clinker-py 0.0.32,
  ncbi-datasets-cli 18.42.0, OpenJDK 11.0.33.1. balsel-augustus: AUGUSTUS 3.5.0.
- InterProScan 5.78-109.0, the final InterProScan 5 release (11 June 2026), from the EBI tarball
  (`scripts/pegasus/install_interproscan.slurm`). The pipeline calls the v5 command line, so InterProScan 6 is not a
  drop-in replacement. Sources: [release notes](https://interproscan-docs.readthedocs.io/en/v5/ReleaseNotes.html),
  [download](https://interproscan-docs.readthedocs.io/en/v5/HowToDownload.html),
  [requirements: Java 11, Python ≥3.8](https://interproscan-docs.readthedocs.io/en/v5/InstallationRequirements.html).

## Resource estimate (before the run)

All values are **[guess]** from reading the code; the report replaces them with measured values (`sacct`,
`/usr/bin/time -v`, output timestamps).

| Step | Main cost | Estimate |
|---|---|---|
| Download 10 assemblies + reference | network | minutes, ~0.4 GB |
| minimap2 asm5, 10 × 29 Mb vs 29 Mb | 3 threads (no `-t`) | < 30 min, a few GB RAM |
| `bedtools genomecov -d` | one line per base | ~29 M lines, ~0.6 GB text |
| AUGUSTUS on the whole reference, run twice | single thread | 1–3 h each |
| Per-base filtering in pure Python (`filter_region_nucleotides`) | O(bases × regions) | 0.5–3 h |
| Mean depth per transcript (pandas masks), run twice | ~10k transcripts × chromosome rows | minutes; ~5–10 GB RAM peak |
| clinker + AUGUSTUS on extracted sequences | per region | minutes per region |
| InterProScan, Pfam only, 4 processes | Java | < 1 h |

SLURM request for the main job: **1 node, 8 CPUs, 48 GB RAM, 24 h**. Expected wall time 6–12 h.
Disk: ~5 GB under the test directory; InterProScan tarball 7.04 GB (unpacked size measured by the install job), under
`/scratch/martinlab/zhaoqi/tools/`; environments ~3–5 GB under the micromamba root.

## How to run

```bash
# on Pegasus, from a clone of this repository (branch phase2-original-run)
bash scripts/pegasus/recon.sh                          # cluster facts, login-node safe
bash scripts/pegasus/setup_env.sh                      # micromamba environments
sbatch scripts/pegasus/install_interproscan.slurm      # InterProScan 5.78-109.0
mkdir -p /scratch/martinlab/zhaoqi/balancing_selection/test/logs
sbatch -p <partition> -o /scratch/martinlab/zhaoqi/balancing_selection/test/logs/%x_%j.out scripts/run_test_10.slurm
```

## Results

(pending)
