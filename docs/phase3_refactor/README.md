# Phase 3: refactor into the `balsel` package

Status: **in progress**. Code on branch `phase3-refactor`.

## Goal

Turn the thesis code (`legacy/input_merged_region/`) into an installable package with a YAML configuration,
logging, resume and tests, **without changing results**, then add the fixes Eric approved for this phase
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

## Fixes in this phase (approved by Eric, 2026-12-07)

| Issue | Change | Effect |
|---|---|---|
| B24 / P2-N1 | flank windows from the first and last gene IDs of the region instead of coordinates | regions at the start of a sequence are no longer lost with "not found"; a region at the last gene no longer uses itself as downstream flank; regions without flank genes on one side are dropped with that reason |
| P2-R4 | `genomic_region_genes.csv` and `all_candidate_genes.txt` use interval overlap; gene list sorted | RefSeq genes that contain the whole region are now listed (and go into the GO input) |
| new | `results/dropped_candidate_regions.tsv` | every candidate region that was not kept, with the reason |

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

(to be filled in)
