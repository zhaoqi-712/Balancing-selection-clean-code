# Balancing-selection-clean-code

Cleaned-up, tested and refactored version of the long-term balancing selection pipeline from the MSc thesis
"Genome-wide depth-based identification of long-term balancing selection in fungi reveals its unexplored genomic features" (Zhaoqi Leng, Wageningen University, 2026).

Original code (read-only source): [BenAuxier/long_term_balancing](https://github.com/BenAuxier/long_term_balancing/tree/main/extract_allele/Scripts/input_merged_region).

Work is organised in phases, one branch per phase, merged into `main` after review.

## Usage (balsel package, phase 3)

```bash
conda env create -f envs/legacy.yml        # minimap2, samtools, bedtools, AUGUSTUS, clinker, Java
# InterProScan is installed separately (scripts/pegasus/install_interproscan.slurm)
pip install -e .                           # installs the `balsel` command
balsel check-config -c config/aspergillus_fumigatus_test10.yml
balsel steps                               # list the 11 steps
balsel run -c config/aspergillus_fumigatus_test10.yml
balsel run -c CONFIG --from-step regions   # rerun from a step (later steps rerun too)
balsel run -c CONFIG --dry-run             # show which steps would run
```

Each finished step writes `.balsel/<step>.json` in the output folder; a new
run skips steps whose outputs exist and whose config is unchanged. On Pegasus,
submit `scripts/pegasus/run_balsel.slurm CONFIG [options]` with `sbatch`.
Defaults and comments for all options are in `src/balsel/default_config.yml`.
See `docs/phase3_refactor/README.md` for the module map, tests and the
comparison with the original code. The thesis scripts are kept in `legacy/` with only the
phase 2 fixes listed in `legacy/README.md`.
