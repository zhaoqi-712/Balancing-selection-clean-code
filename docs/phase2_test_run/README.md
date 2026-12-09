# Phase 2: test run of the original pipeline (10 genomes)

Status: **finished** (2026-12-07), waiting for Zhaoqi Leng's review at checkpoint 2.

## Goal

Run the thesis code (`legacy/input_merged_region/`) on Pegasus with 10 *Aspergillus fumigatus* assemblies against the
Af293 RefSeq reference, fix only what blocks the run, log every bug (`bug_log.md`), and save the outputs as the
baseline for phase 3.

## Code that is run

`legacy/input_merged_region/` = original commit `f7ffb5a` plus the changes listed in `legacy/README.md`:
fixed random seed (D3), B1 and B2 fixes (D4). Regression tests: `tests/legacy/`.

A second run of the same assemblies with the seed fix only (no B1/B2 fixes) measures how much B1 and B2 change the
results. It runs from branch `phase2-compare-no-b1b2` (B1 and B2 reverted) in its own base path
(`/scratch/martinlab/zhaoqi/balancing_selection/test_no_b1b2`), so it repeats every step.

## Inputs

| Item | Value | Status |
|---|---|---|
| Reference | `GCF_000002655.1` (from the old launcher `not_used/2_aspergillus_fumigatus.py:9`) | **verified**: Af293, ASM265v1, 29,384,958 bp, chromosomes `NC_007194.1`–`NC_007201.1` |
| AUGUSTUS species | `aspergillus_fumigatus` | **verified**: present in AUGUSTUS 3.5.0 config |
| Assemblies | 10 test strains chosen by `scripts/select_assemblies.py`, plus Af293's GenBank copy `GCA_000002655.1` (Zhaoqi Leng's decision), so **N = 11**; list in `data/accessions/aspergillus_fumigatus_test10.txt` | **done**, see [`assembly_selection.md`](assembly_selection.md) |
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

### Jobs

| Job | What | Node | Wall time | Peak memory | State |
|---|---|---|---|---|---|
| 139006618 | InterProScan install + smoke test | | 1:23:15 | | COMPLETED |
| 139006628 | Main run, commit `f8df97c` (B1+B2+seed) | cpu051, Xeon Gold 6148 | 2:57:10 | 22.6 GB (job), 6.7 GB (largest process) | OUT_OF_MEMORY (pipeline exit 0), see P2-09 |
| 139007143 | Copy of the baseline outputs | cpu094 | 0:00:23 | | COMPLETED |
| 139007144 | InterPro stage only, commit `ca3af93` (P2-07..P2-09) | cpu043 | 0:13:43 | 25.3 GB (job, 80 GB requested) | COMPLETED |
| 139007260 | Comparison run, branch `phase2-compare-no-b1b2` (`b43dc5f`, B1+B2 reverted, P2-07..09 kept) | cpu043 | 2:29:27 | 26.0 GB (job), 7.3 GB (largest process) | COMPLETED |

Main run CPU: user 19,530 s, system 796 s (191% of one core on average). Run directory:
`/scratch/martinlab/zhaoqi/balancing_selection/test/runs/baseline_20261206_223400/` (`run_info.yml`, `pipeline.log`,
`time_v.txt`, `output_timestamps.tsv`). Frozen copy of all outputs: `.../baseline_20261206_223400/outputs/`.

### Time per step (from the timestamps in `pipeline.log`, EST)

| Step | Start | End | Time |
|---|---|---|---|
| Download 11 assemblies + reference, minimap2, BAM | 22:34 | 22:36 | ~2 min (minimap2 57 s, 1.2 GB) |
| AUGUSTUS on the reference, GFF output | 22:36 | 23:28 | 52 min |
| AUGUSTUS on the reference again, GFF3 output (P2-R1) | 23:28 | 00:21 | 53 min |
| Depth per base / gene / region | 00:23 | 00:26 | ~3 min |
| Candidate merging, grouping, result tables | 00:26 | 00:27 | < 1 min |
| Sequence extraction + AUGUSTUS per region, clinker (31 regions) | 00:27 | ~01:00 | ~33 min |
| Extra sequences for InterPro, clinker comparison, InterProScan | ~01:00 | 01:31 | ~31 min |

The two AUGUSTUS runs on the reference take 60% of the wall time. Measured disk use: 1.8 GB under
`test/aspergillus_fumigatus/` (depth_calculation 679 MB, interpro_analysis 340 MB, genome_assemblies 306 MB,
results 167 MB, alignment 123 MB).

### Candidates

- AUGUSTUS predicted 8,681 genes on the reference (RefSeq: 9,823 mRNAs).
- **31 candidate regions** with **72 AUGUSTUS genes**, covering **104 RefSeq genes**
  (`results/aspergillus_fumigatus_final_candidates.xlsx`, `results/genomic_region_genes.csv`).
- Mean depth of the candidate genes: 3–8 of 11 assemblies (27–73%).
- One region was dropped with a warning: `NC_007196.1:400-4431`, at the start of chromosome 3 (P2-R2, known issue B24).
- Full list of regions with RefSeq locus tags and products: [`candidates.tsv`](candidates.tsv). Column `source` says
  whether the gene is listed in the CSV, the XLSX, or both (they use different overlap rules, P2-R4).

### Clinker

31 HTML plots, one per region: `test/aspergillus_fumigatus/results/clinker_results/<region>_plot.html`
(2.5–15.6 MB each). Comparison data for the InterPro step: `interpro_analysis/clinker_comparison/`.

### Known balancing-selection loci

Checked against the Af293 RefSeq annotation used in the run (`GCF_000002655.1_genomic.gff`) and against
Auxier et al. 2024, *Mol Biol Evol* 41: msae079
([PMC11138114](https://pmc.ncbi.nlm.nih.gov/articles/PMC11138114/)).

| Locus | Af293 genes (RefSeq) | Found? | Evidence |
|---|---|---|---|
| **MAT locus** | AFUA_3G06160 MAT1-2-4, AFUA_3G06170 MAT1-2-1 (NC_007196.1:1,523,105–1,525,609) | **Yes**, region `g3347.t1-g3348.t1` | InterPro: ref allele (Af293 + 3 assemblies) has PF00505 HMG box (MAT1-2-1); divergent allele (7 assemblies) has PF04769 MAT alpha1 HMG box (MAT1-1-1). Depth 4/11. |
| **hetE** (chr 6) | Paper: NACHT/Ankyrin candidate next to AFUA_6G07020 (*boi1*), with a *rosA* orthologue in the locus | **Yes**, region `g6915.t1-g6917.t1` | Region holds AFUA_6G07010 RosA, AFUA_6G07020 Boi1, AFUA_6G07030 NACHT/Ankyrin protein. InterPro shows different domain sets in the two allele groups. |
| hetA (chr 2), hetB (chr 5), hetC (chr 6), hetD (chr 8) | Paper gives no Af293 locus tags or coordinates | **Not confirmed** | Needs the paper's supplementary data. Possible matches by domain content only **[guess]**: hetA has PNP_UDP (Pfs) + NB-ARC domains → AFUA_2G00910 (Pfs, NB-ARC, TPR) or AFUA_2G17420 (Pfs, NB-ARC), both chr 2 candidates; hetD has a single PNP_UDP domain → AFUA_8G01500 (Pfs) or AFUA_8G06400 (Pfs, NB-ARC, Ankyrin), chr 8. No candidate matches hetB (chr 5, CHAT protease) or hetC (chr 6, patatin). |

None of the 13 RefSeq genes annotated as "HET domain" / "HET-C" lies in a candidate region.

### InterPro annotation

| | Baseline (job 139006628) | InterPro re-run (job 139007144) |
|---|---|---|
| Regions with a protein FASTA | 30 (g5296.t1 skipped: no reference gene in the clinker data) | 30 (same) |
| Regions with an InterProScan result | 23 (1 empty) | 30 (g5778.t1-g5779.t1 empty: no Pfam hit) |
| FASTA records empty / with comment text | 16 / 10+ | 0 / 0 |
| Regions / rows in `interpro_annotation.xlsx` | 24 / 94 | 30 / 111 |
| `interpro_annotation.xlsx` md5 | `b7bb4e9c44aaf77e0068fcf93c9d9ce8` | `fb1066f097dd7c0b4212e5547864a722` |

Re-run output: `test/aspergillus_fumigatus/interpro_rerun_20261207_014157/`.

The 6 regions that were missing from the baseline table and are now annotated: g1534.t1-g1536.t1, g4143.t1-g4145.t1,
g5230.t1-g5231.t1, g7316.t1-g7318.t1, g8329.t1, g8606.t1. In the other 24 regions the domain sets are unchanged
(including the MAT and hetE regions); only g8092.t1 has one row fewer for the divergent allele, with the same domains.
g5778.t1-g5779.t1 runs to completion but its 17 proteins have no Pfam hit.

### Effect of the B1 and B2 fixes (comparison run 139007260)

Same 11 assemblies, seed 42, B1 and B2 reverted. Comparison script and full output on Pegasus:
`test/adhoc/compare_no_b1b2_20261207.py` / `.out`.

| Output | Baseline (B1+B2 fixed) | Without B1/B2 fixes |
|---|---|---|
| Candidate regions | 31 | 31; 30 shared, `g8092.t1` replaced by `g3230.t1-g3232.t1` |
| Final candidate genes (xlsx rows) | 72 | 74 (71 shared rows, identical in all columns) |
| Ref/divergent assembly groups (30 shared regions) | | identical in all 30 |
| Upstream flank genes | e.g. g1382–g1386 for g1387.t1 | shifted by one gene in all 30 regions, e.g. g1383–g1387 (includes the candidate itself) |
| Downstream flank genes | | identical |
| Extracted sequences (361 shared files) | | same contig in all; different start (288) or end (68, minus strand) in 356; 5 identical |
| Contig chosen for extraction | | identical (0 differences) |
| Warning `NC_007196.1:400-4431 not found` | present | absent |
| Wall time | 2:57:10 | 2:29:27 |

- **B1** changes the upstream flank in every region. With the fix the extracted sequences are slightly longer, by one
  gene upstream (e.g. 34,121 → 35,970 bp for g1387.t1 in Af293), and one region differs. Candidate genes,
  depth and groups of the shared regions do not change.
- The swapped regions are `g8092.t1` (NC_007200.1:1,688,961-1,698,384, AFUA_7G06920–06940; kept only with the fix)
  and `g3230.t1-g3232.t1` (NC_007196.1:1,026,478-1,036,187, AFUA_3G03740–03760; kept only without the fix). Depth
  tables are byte-identical in both runs and both regions pass the flank-depth filter (2.2) with either window, so
  they are dropped in the alignment/grouping step, which logs nothing when it drops a candidate. Which exact test
  drops them is **not yet confirmed** (needs a single-candidate re-run with extra printing).
- B1 and B24 interact at chromosome starts: when a candidate starts at the first gene of a sequence (here
  NC_007196.1:400-4431 = g2918.t1 + g2919.t1), the fixed `<` finds no upstream window and the candidate is dropped
  with the "not found" warning. Without the fix it went on with an upstream window of only itself. In this run it
  was dropped later in both versions, so the final list is not affected.
- In 6 shared regions on chromosomes 5–8 a different representative assembly was drawn for the clinker plots. All
  draws use one random stream in region order (`make_outputs.random_select_assembly`), so changing one region shifts
  the draws of the later ones **[inference]**. The groups themselves are the same.
- **B2** has no effect on these 11 assemblies: the contig name kept by the original code (text after the last `_`,
  e.g. `CM000169.1`) is unique within each assembly, so the substring match found the right contig every time. Only
  the contig name stored in `candidate_data_summary.json` changes. B2 still matters for assemblies whose contig names
  contain `_` or are substrings of each other (tested in `tests/legacy/test_b2_contig_names.py`).

### Problems found during the run

See [`bug_log.md`](bug_log.md): P2-07 to P2-09 (fixed, InterPro stage only), P2-R1 to P2-R3 (logged, not changed),
plus the CSV/XLSX RefSeq gene mismatch (P2-R4).

## Decisions needed at checkpoint 2

1. **InterPro-stage fixes P2-07..P2-09** were made without asking first, because they are parsing/listing bugs with
   clear evidence and do not touch candidate detection. Keep them? (They only add annotations for 6 regions.)
2. **P2-R1** (AUGUSTUS run twice on the reference, 60% of the wall time): run once in Phase 3? Same predictions.
3. **P2-R4** (CSV and XLSX use different overlap rules for RefSeq genes): use one rule in Phase 3? Changes the gene
   lists and `all_candidate_genes.txt` (GO input), not the regions.
4. **B24 / chromosome-start candidates** (now dropped with a warning after the B1 fix): fix in Phase 3?
5. **Baseline for Phase 3**: the outputs of job 139006628 (frozen copy) plus the InterPro re-run
   (`interpro_rerun_20261207_014157`) as the reference for `interpro_annotation.xlsx`.
6. Memory: the full pipeline needs ~27 GB with 4 parallel InterProScan runs; request 64–80 GB in later runs.
