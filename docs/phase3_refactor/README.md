# Phase 3: refactor into the `balsel` package

Status: **in progress**. Code on branch `phase3-refactor`.

## Goal

Turn the thesis code (`legacy/input_merged_region/`) into an installable package with a YAML configuration,
logging, resume and tests, **without changing results**, then add the fixes Zhaoqi Leng approved for this phase
(P2-R4, B24).

Plan, in this order:

1. Faithful port (commits up to `1102ebb`): same algorithm, same output files and layout as the thesis code.
   Checked on synthetic data against the legacy code (tests) and on Pegasus against the phase 2 baseline.
2. Fixes (commit `372c73c`): B24 / P2-N1 and P2-R4, each with tests; a second Pegasus run shows the effect.

## Layout

| Module | Thesis code | Content |
|---|---|---|
| `config.py`, `default_config.yml` | hard-coded values in `run_analysis.py` | settings, defaults = thesis values, validation |
| `paths.py` | path strings in `run_analysis.py` | every file location (same layout as the thesis code) |
| `log.py`, `tools.py` | `print`, `subprocess.run` | logging to console and `<main>/logs/`, external commands |
| `download.py` | `prepare_alignment.py` | NCBI download, FASTA header prefix, minimap2 alignment |
| `augustus.py` | `make_outputs.run_augustus_on_fasta`, `prepare_alignment.prepare_augustus_reference` | AUGUSTUS |
| `gff.py` | `load_reference.py`, `prepare_alignment.extract_annotations` | GFF reading, ID tables |
| `depth.py` | `depth_calculation.py` | depth per base, intermediate-depth regions, mean depth per gene |
| `merge.py` | `merge_region.py` | candidate genes and candidate regions |
| `positions.py` | `analyze_position.py` | flank windows, allele groups, flank positions per assembly |
| `tables.py` | `make_outputs.find_region_gene`, `extract_candidates`, `sta_summary.py` | result tables, statistics |
| `sequences.py` | `make_outputs.py` (extraction part) | sequences for clinker and InterPro |
| `clinker.py` | `visualization_clinker.py` | clinker plots and comparison tables |
| `interpro.py` | `load_clinker_csv.py` | anchor genes, idiomorph proteins, InterProScan, annotation table |
| `pipeline.py` | `run_analysis.run_whole_analysis` | the 11 steps and the resume logic |
| `cli.py` | `argparse` in `run_analysis.py` | `balsel run / steps / check-config` |

Not ported (not called by `run_analysis.py`): `a_validate_tool.py` (simulation for Figure 11), `go_annotation.py`,
`identify_het_gene.py`, `doublecheck_alignment.py`, `test_script.py`, `not_used/`.

## Steps and resume

```
balsel steps
 1. download             download assemblies and reference from NCBI
 2. align                minimap2 alignment of all assemblies to the reference
 3. annotate_reference   AUGUSTUS on the reference, filtered annotations
 4. depth                depth per base and mean depth per gene
 5. regions              candidate regions, flanks and allele groups
 6. tables               result tables and statistics
 7. sequences            sequences and AUGUSTUS for the clinker plots
 8. clinker_plots        clinker HTML plots
 9. interpro_sequences   extra sequences for InterPro
10. clinker_data         clinker comparison tables
11. interpro             idiomorph proteins and InterProScan
```

- A finished step writes `<base_path>/<species>/.balsel/<step>.json` with a fingerprint of the settings it uses.
- `balsel run -c config.yml` skips steps that are done, still have their outputs and whose settings did not change;
  once a step runs, every later step runs too.
- `--from-step NAME` reruns from that step, `--to-step NAME` stops after it, `--force` reruns everything,
  `--dry-run` shows the plan.
- A step that reruns first deletes its own output folder (only folders inside the run folder), so no files from an
  earlier run are mixed in.
- The random draws (steps 7 and 9) start from `seed`; the state after step 7 is saved, so a resumed step 9 draws the
  same assemblies as an uninterrupted run.
- `PYTHONHASHSEED` is set to 0 by the CLI (it restarts itself if needed): the thesis code feeds `set()` order into the
  draws.

## Configuration

Minimal file (`config/aspergillus_fumigatus_test10.yml`):

```yaml
species: aspergillus_fumigatus
reference_genome: GCF_000002655.1
augustus_species: aspergillus_fumigatus
base_path: /scratch/martinlab/zhaoqi/balancing_selection/test_phase3
assembly_list: data/accessions/aspergillus_fumigatus_test10.txt
```

All other settings and their thesis values are in `src/balsel/default_config.yml` (depth window 0.2–0.8 × N,
merge distance 2, region length > 200 bp, gene length > 300 bp, overlap ≥ 100 bp, 5 + 5 flank genes,
interval difference < 250%, 7 + 15 assemblies, extend 5 kb, clinker identity 0.3 / 0.01, InterPro thresholds
0.85 / 0.4 / 0.6). `balsel check-config -c FILE` prints the full settings. Unknown keys are rejected.

## Changes that do not change outputs

| Change | Why |
|---|---|
| The two AUGUSTUS runs on the reference (GFF and GFF3) run in parallel | P2-R1: halves the longest step; same predictions |
| FASTA header prefix is added once (idempotent) | the thesis code added it again on every run |
| Directory listings and clinker inputs are sorted | the thesis code used `os.listdir` order, which depends on the file system |
| InterProScan runs in the annotation folder | its `temp/` folder no longer lands in the code folder |
| Assembly FASTA files are indexed (`SeqIO.index`) | the thesis code re-read the whole file for every extraction |
| Failures stop the run (download, missing reference files) | the thesis code printed a warning and went on |
| `print` → logging; every dropped candidate region is logged with its reason | traceability |

## Fixes in this phase (approved by Zhaoqi Leng, 2026-12-07)

| Issue | Change | Effect |
|---|---|---|
| B24 / P2-N1 | flank windows from the first and last gene IDs of the region instead of coordinates | regions at the start of a sequence are no longer lost with "not found"; a region at the last gene no longer uses itself as downstream flank; regions without flank genes on one side are dropped with that reason |
| P2-R4 | `genomic_region_genes.csv` and `all_candidate_genes.txt` use interval overlap; gene list sorted | RefSeq genes that contain the whole region are now listed (and go into the GO input) |
| new | `results/dropped_candidate_regions.tsv` | every candidate region that was not kept, with the reason |
| P3-Q3 (approved 2026-12-07) | the flank depth filter divides the summed depth by the number of flank genes that exist, not by the configured 5 | near a sequence end (1-4 flank genes on one side) the mean depth was underestimated (2 genes of depth 5 gave 2.0 instead of 5.0). Can only let more regions pass. On the test-10 data no pass/fail changes (g5.t1-g7.t1 upstream 4.12 → 5.15, g7575.t1-g7578.t1 downstream 0.80 → 1.00) |
| P3-Q1 (approved 2026-12-07) | InterPro domains of each protein are ordered by position (N- to C-terminal) before the annotation table is built; rows are sorted by assembly before grouping | `interpro_annotation.xlsx` no longer depends on InterProScan's row order: the same domains always form one row, and `assembly_id` lists are sorted. Domain content per assembly is unchanged |

## Tests

```bash
PYTHONHASHSEED=0 PYTHONPATH=src python -m pytest -q tests
```

- `tests/unit/`: each module against the legacy function on random inputs (depth filters, merging, flank windows,
  alignments from synthetic BAM files with random CIGARs, the full flank analysis, tables, extraction and random
  draws, clinker table parsing, anchor genes, protein files, annotation table), config validation and the resume
  logic.
- `tests/e2e/`: the pipeline on a synthetic genome with the real tools (minimap2, samtools, bedtools, AUGUSTUS,
  clinker), compared file by file with the legacy code run on the same files (skipped if a tool is missing).
- `tests/legacy/`: the phase 2 regression tests for the legacy code.

## Pegasus runs

### Run 1: faithful port (job 139007412, commit 1102ebb)

Same 10 assemblies, config `config/aspergillus_fumigatus_test10.yml`,
`base_path` `/scratch/martinlab/zhaoqi/balancing_selection/test_phase3`.
COMPLETED, exit 0, elapsed 1:47:44 (baseline: 2:57), TotalCPU 5:00:11,
peak RSS about 25 GB (80 GB requested). The only ERROR lines in the log are 30
InterProScan "Lookup version check failed" messages (harmless; the online
lookup service runs a different version).

Seconds per step:

| step | s | step | s |
|---|---|---|---|
| download | 14.3 | sequences | 1300.5 |
| align | 59.5 | clinker_plots | 496.9 |
| annotate_reference | 2695.7 | interpro_sequences | 296.9 |
| depth | 231.2 | clinker_data | 526.9 |
| regions | 19.6 | interpro | 804.3 |
| tables | 13.2 | | |

`scripts/compare_outputs.py` against the phase 2 baseline snapshot
(`test/runs/baseline_20261206_223400/outputs`):
`same: 1593, present: 33, DIFFERENT: 101, DIFFERENT table: 1, ONLY IN NEW: 6`
(`present` = html/bai/fai, existence only).

Identical: BAM, assemblies, reference files including both AUGUSTUS runs,
depth files, statistics, `candidate_data_summary.json`, the final candidates
xlsx, `genomic_region_genes.csv`, and all 1557 extracted region `.fa`/`.gff3`
files for clinker and InterPro.

All differences are in the InterPro stage and have known causes:

1. `protein_extraction/*_protein.fasta` (30 files) and
   `interpro_annotation/*_protein.tsv` (9 different, 6 only in new): the
   P2-07..09 parsing fixes. After sorting records, the fasta files equal the
   phase 2 InterPro rerun (`interpro_rerun_20261207_014157`, which already had
   the fixes); the tsv files equal it on columns 1-13 after sorting. The 6
   new tsv files are regions where InterProScan failed in the baseline.
2. `clinker_comparison/*_data.txt` and `transformed_clinker_data/*.csv`
   (31 + 31 files): clinker inputs are now sorted; the legacy code used
   `os.listdir` order. The set of unordered pairs and the row counts are the
   same, but about half of the pairs swap query and target (39 of 78 for
   g1387.t1), and clinker identity/similarity are not symmetric.
3. `results/interpro_annotation.xlsx` (112 rows; rerun 111): follows from 1
   and 2. Per (region, label) row counts match the rerun except g8092.t1
   diver_allele (4 vs 3), because the legacy code groups rows by the string
   of the domain list, so the same domains in another order form a separate
   row. Other differences are the order of assembly and gene lists. Open
   question for Zhaoqi Leng; not changed.

### Run 2: with the B24 and P2-R4 fixes (job 139007704, commit f7eba8d)

The faithful outputs were first copied to
`test_phase3_faithful/aspergillus_fumigatus` (job 139007703). Then
`balsel run --from-step regions` in `test_phase3`. COMPLETED, exit 0, elapsed
0:57:20, TotalCPU 3:23:12, peak RSS about 25 GB. Same log messages as run 1
(InterProScan lookup warnings; `g5296.t1 did not find reference gene in
clinker data`).

| step | s |
|---|---|
| regions | 19.5 |
| tables | 13.4 |
| sequences | 1276.7 |
| clinker_plots | 495.4 |
| interpro_sequences | 287.0 |
| clinker_data | 518.0 |
| interpro | 815.8 |

`compare_outputs.py` against run 1:
`same: 1690, present: 33, DIFFERENT: 10, DIFFERENT table: 1, ONLY IN NEW: 1`.

**Final candidates: unchanged.** `aspergillus_fumigatus_final_candidates.xlsx`
and `candidate_data_summary.json` are identical (31 regions, 72 rows, same
coordinates), and so are all extracted sequences, protein FASTA files and
clinker tables. The two candidates near a sequence end that B24 is about
(NC_007196.1:400-4431 and NC_007200.1:2018564-2054874) were not in the final
set before either; they are now dropped with an explicit reason.

**Gene lists (P2-R4).** `genomic_region_genes.csv` (results and
statistics_data) changes only in `RefSeq_genes` / `RefSeq_gene_num`; four
regions gain one gene each, none lose one (100 → 104 genes):

| region | location | before → after | added |
|---|---|---|---|
| g1387.t1 | NC_007194.1:4615279-4616253 | 0 → 1 | AFUA_1G16900 |
| g5349.t1 | NC_007198.1:258259-258708 | 0 → 1 | AFUA_5G01005 |
| g7316.t1-g7318.t1 | NC_007199.1:2895932-2901321 | 3 → 4 | AFUA_6G11620 |
| g8329.t1 | NC_007201.1:588907-589254 | 0 → 1 | AFUA_8G02250 |

These are exactly the four genes that were in the xlsx but not in the CSV
(P2-R4); the CSV and the xlsx now agree. `all_candidate_genes.txt` (GO input)
gains the same four genes and is now written sorted.

**Dropped regions.** The new `results/dropped_candidate_regions.tsv` lists 17
candidate regions: 7 "empty allele group", 5 "flank depth", 2 "too few
assemblies", 1 "small allele group" and 2 "at sequence end". It also explains
the phase 2 B1/B2 question: g3230.t1-g3232.t1 is dropped because its
reference allele group has only 1 assembly (minimum 1.10 → 2); with the
upstream window of the unfixed code its grouping differed.

**Other differences: row order only.** Six InterProScan TSV files differ only
in row order (identical on columns 1-13 after sorting; same protein input).
`interpro_annotation.xlsx` has 112 rows in both runs; 13 rows differ in the
order of the domain/IPR/GO lists, and one (g8576 ref) in the representative
assembly, because the legacy table code groups by the string of the domain
list and takes the first assembly it sees (see open questions).

### Run 3: P3-Q1 and P3-Q3 (job 139020557, commit a4864a1)

The run 2 outputs were first copied to `test_phase3_fixed` (job 139020555);
the test suite passed on Pegasus (job 139020556, 100 tests). Then
`balsel run --from-step regions` in `test_phase3`: COMPLETED, exit 0, 1:07:51.

| step | s |
|---|---|
| regions | 22.1 |
| tables | 14.0 |
| sequences | 1595 |
| clinker_plots | 549 |
| interpro_sequences | 365 |
| clinker_data | 589 |
| interpro | 923 |

`compare_outputs.py` against run 2:
`same: 1693, present: 33, DIFFERENT: 8, DIFFERENT table: 1`.

- Final candidates xlsx, `candidate_data_summary.json` and
  `dropped_candidate_regions.tsv`: identical. P3-Q3 changes no pass/fail
  decision on this data set.
- 8 InterProScan TSV files: identical after sorting (InterProScan row order
  only).
- `interpro_annotation.xlsx`: 112 → 94 rows, still 30 regions and 300
  assembly entries. Rows in 10 regions merged because their domains were the
  same in a different order (e.g. g1539.t1 diver_allele `[DUF7779,
  Tetratricopeptide repeat]` and `[Tetratricopeptide repeat, DUF7779]`).
  Per (region, label), the sets of assemblies, domains, IPR entries and GO
  terms are unchanged, and no assembly appears in two rows of one region.
- Stability: the table rebuilt with the new code from the run 2 TSV files is
  identical to the run 3 table (both 94 rows), although InterProScan wrote
  rows in another order.

## Questions raised in this phase

1. `interpro_annotation.xlsx` depended on the row order of InterProScan output,
   which changes between runs (InterProScan is multi-threaded; six TSV files
   differed only in row order between runs 1 and 2 with identical protein
   input). Domain lists were grouped as strings in the order they appear, so
   the same domains in a different order gave a separate row (g8092.t1
   diver_allele: 4 rows vs 3), and the assembly list order varied. Fixed
   (P3-Q1, approved by Zhaoqi Leng): domains are ordered by position on the protein,
   assemblies are sorted before grouping.
2. clinker comparison direction (checked, no change proposed). About half of
   the pairwise comparisons now run in the other direction than in the thesis
   run, because inputs are sorted instead of `os.listdir` order. clinker's
   identity (matches / alignment columns without double gaps, global
   alignment, BLOSUM62) is symmetric except when several alignments share the
   best score and Biopython returns a different first one. With clinker's
   aligner settings, 11 of 300 random protein pairs gave different values in
   the two directions, all unrelated pairs (identity 0.14-0.17, difference
   <= 0.02); homologous pairs were identical. The thresholds used are 0.4 and
   0.85, and `load_clinker_table` writes both directions with the same value.
   The faithful run (sorted) and the phase 2 InterPro rerun (`os.listdir`
   order) extracted identical proteins for all 30 regions, so the same anchor
   and idiomorph genes were chosen.
