# Reproducing the runs

Every run reported in this repository can be repeated from the files in it: the assembly list, the
configuration, the environment lock files and the commit. This page lists them. Run times are from the GWU
Pegasus cluster (8 CPUs per job).

## What fixes a result

| item | where |
|---|---|
| code | the commit printed at the top of every SLURM log (`git commit: ...`) and stored as `balsel_version` in `.balsel/<step>.json` |
| settings | `config/*.yml` plus the defaults in `src/balsel/default_config.yml`; the merged settings of a run are saved in `<output>/.balsel/config_used.yml` |
| input genomes | `data/accessions/*.txt` (md5 below); NCBI accessions carry a version suffix, so the sequences are fixed |
| reference | RefSeq accession in the config (genome and GFF are downloaded with `datasets`) |
| tools | `envs/legacy.lock.yml`, `envs/augustus.lock.yml`; InterProScan 5.78-109.0 |
| random draws | `seed: 42` and `PYTHONHASHSEED=0` (set by `balsel` itself) |

Two things are not fixed by these files: InterProScan's online lookup service (it reports a version
mismatch and the local analysis is used instead), and NCBI metadata, which changes as new assemblies are
added. The selection scripts therefore save the metadata report they used.

## Environment

```bash
conda env create -f envs/legacy.lock.yml
conda env create -f envs/augustus.lock.yml       # CONDA_OVERRIDE_ARCHSPEC=x86_64_v3 on AVX-512 hosts
conda activate balsel-legacy && pip install -e .
```

On Pegasus: `bash scripts/pegasus/setup_env.sh` and `sbatch scripts/pegasus/install_interproscan.slurm`.

## Runs

All `balsel` runs are started from the repository root with

```bash
sbatch -A <account> -p cpu -o <log dir>/%x_%j.out scripts/pegasus/run_balsel.slurm <config> [options]
```

or, without SLURM, `balsel run -c <config> [options]`. Change `base_path` in the config to a folder of your
own first.

| run | config | assembly list (N, md5) | commit | result | report |
|---|---|---|---|---|---|
| Phase 2 baseline (thesis code) | `scripts/run_test_10.sh` | `aspergillus_fumigatus_test10.txt` (11, `00a70099…`) | `ca3af93` | 31 regions | [phase2_test_run](phase2_test_run/README.md) |
| Phase 3 check, *A. fumigatus* | `aspergillus_fumigatus_test10.yml` | same | `a4864a1` | 31 regions (1 h 48 min for the first full run) | [phase3_refactor](phase3_refactor/README.md) |
| *N. crassa* | `neurospora_crassa_test.yml` (`--to-step tables`) | `neurospora_crassa_test.txt` (9, `469a48ce…`) | `2f4d301` | 724 regions | [species_test](species_test/README.md) |
| *B. cinerea* | `botrytis_cinerea_test.yml` | `botrytis_cinerea_test.txt` (21, `e293cee6…`) | `2f4d301` | 121 regions | [species_test](species_test/README.md) |
| *C. parasitica* | `cryphonectria_parasitica_test.yml` | `cryphonectria_parasitica_test.txt` (21, `4ee2b9e5…`) | `2f4d301` | 37 regions, 2 h 40 min | [species_test](species_test/README.md) |
| Phase 4, N = 50 | `aspergillus_fumigatus_n50.yml` | `aspergillus_fumigatus_n50.txt` (50, `870f7db0…`) | `7b418dd` | 26 regions | [phase4_scaling](phase4_scaling/assembly_selection.md) |
| Phase 4, N = 100 | `aspergillus_fumigatus_n100.yml` | `aspergillus_fumigatus_n100.txt` (100, `7ec17bb1…`) | `7b418dd` | 24 regions | [phase4_scaling](phase4_scaling/assembly_selection.md) |

The phase 4 rows give the result of the steps up to `tables`; the later steps were still running when this
page was written.

## Assembly lists

Each list was built with `scripts/select_assemblies.py` from the NCBI metadata of the day; the exact
commands are in the report linked in the table:

- *A. fumigatus* test set and phase 4 lists: [phase2_test_run/assembly_selection.md](phase2_test_run/assembly_selection.md)
  and [phase4_scaling/assembly_selection.md](phase4_scaling/assembly_selection.md).
- Other species: [species_test/README.md](species_test/README.md#assembly-selection).

Rerunning the selection later gives a different list as NCBI adds assemblies, so use the committed lists
to repeat a run.

## Comparing two runs

`scripts/compare_outputs.py <old dir> <new dir>` compares two output folders file by file. It ignores run
folder paths inside files, the row order of InterProScan tables and temporary folders, and exits with 0
when the results are the same.

```bash
python scripts/compare_outputs.py /path/to/run_a/aspergillus_fumigatus /path/to/run_b/aspergillus_fumigatus
```
