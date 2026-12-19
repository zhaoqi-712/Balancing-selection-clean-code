# balsel: depth-based detection of long-term balancing selection in fungi

[![tests](https://github.com/zhaoqi-712/balancing-selection-clean-code/actions/workflows/tests.yml/badge.svg)](https://github.com/zhaoqi-712/balancing-selection-clean-code/actions/workflows/tests.yml)

`balsel` finds genomic regions that are likely maintained by **long-term balancing selection** in a
fungal species, such as mating-type idiomorphs and heterokaryon-incompatibility (*het*) genes. At these loci
the alleles are so divergent that they do not align to each other, so SNP-based scans miss them. `balsel`
turns this into the signal: it aligns many genomes of one species to a reference and looks for genes that
only part of the strains align to, between flanking genes that all strains share.

<p align="center">
  <img src="docs/img/concept.svg" width="860"
       alt="Reference genes with k flank genes on each side of a candidate region. Strains of the reference allele group align over the whole region; strains of the divergent allele group align only at the flanks. The alignment depth drops from N to an intermediate value (between lo·N and hi·N) over the candidate region.">
  <br><em>The signal: conserved flanks, and a middle part that only some strains align to. N: number of assemblies;
  k: flank genes per side; lo·N to hi·N: intermediate depth window (defaults 5, 0.2, 0.8).</em>
</p>

This repository is the cleaned-up, tested version of the pipeline from the MSc thesis

> Zhaoqi Leng (2026). *Genome-wide depth-based identification of long-term balancing selection in fungi
> reveals its unexplored genomic features.* MSc thesis, Wageningen University.

The original thesis scripts
([BenAuxier/long_term_balancing](https://github.com/BenAuxier/long_term_balancing/tree/main/extract_allele/Scripts/input_merged_region))
are kept in [`legacy/`](legacy/README.md), unchanged except for documented bug fixes. With the default
settings, `balsel` reproduces the results of that code file by file on the 10-genome test set, apart from
the documented fixes ([phase 3 report](docs/phase3_refactor/README.md)).

**Contents:** [How it works](#how-it-works) · [Results on *A. fumigatus*](#results-on-a-fumigatus) ·
[Installation](#installation) · [Quick start](#quick-start) · [Options](#options) ·
[Outputs](#outputs) · [Documentation](#documentation) · [Project status](#project-status)

## How it works

<p align="center">
  <img src="docs/img/pipeline.svg" width="900"
       alt="Eleven steps in three stages. Prepare: download, align, annotate_reference. Detect: depth, regions, tables. Characterise: sequences, clinker_plots, interpro_sequences, clinker_data, interpro.">
</p>

Letters stand for values you can set; the numbers in brackets are the defaults (thesis settings). The full
list of letters is in the [method](docs/method.md#2-notation).

| symbol | meaning | default |
|---|---|---|
| *N* | number of assemblies in your list | – |
| *lo*, *hi* | intermediate depth window, as fractions of N | 0.2, 0.8 |
| *k* | flank genes on each side of a region | 5 |
| *f* | minimum mean flank depth, as a fraction of N | 0.2 |
| *g* | minimum size of each allele group, as a fraction of N | 0.1 |
| *m*, *s* | assemblies drawn per allele group for the clinker plots and for InterPro | 7, 15 |

| stage | what happens |
|---|---|
| **Prepare** | The assemblies and the reference (genome and GFF3) are downloaded from NCBI, or the reference is taken from local files. Every assembly is aligned to the reference with minimap2. AUGUSTUS predicts the reference genes, which are the units of the analysis. |
| **Detect** | `depth`: a gene is a **candidate** when its mean depth lies within a set range, *lo*·*N* to *hi*·*N* (default 0.2–0.8 N), and it is long enough. `regions`: neighbouring candidates are merged into regions. A region is **kept** when its *k* upstream and *k* downstream flank genes (default 5) are aligned in enough strains (mean depth at least *f*·*N* on one side, default 0.2 N) and the strains fall into two allele groups of at least *g*·*N* each (default 0.1 N). Every dropped region is listed with the reason. `tables`: the result tables. |
| **Characterise** | For each kept region, the sequence is extracted from *m* randomly drawn strains of each allele group (default 7), annotated with AUGUSTUS and compared with clinker (synteny plots). In a larger sample (*s* per group, default 15), the genes between conserved anchor genes are the idiomorph genes; their protein domains are annotated with InterProScan (Pfam). |

The exact rules, with every threshold and its code location, are in the [method](docs/method.md).

## Results on *A. fumigatus*

Tested with 11, 50 and 100 *A. fumigatus* genomes against the Af293 reference
([phase 4 report](docs/phase4_scaling/README.md)). All six known balancing-selection loci are found at every
N, and their two allele groups carry different protein domains:

| locus | Af293 genes | domains, divergent group | domains, reference group |
|---|---|---|---|
| *hetA* | AFUA_2G17420 | nucleoside phosphorylase + NB-ARC | nucleoside phosphorylase |
| *hetB* | AFUA_5G01005 | CHAT | none |
| *hetC* | AFUA_6G13820 | patatin-like phospholipase | none |
| *hetD* | AFUA_8G01480-01500 | potassium channel (+ nucleoside phosphorylase in 10 of 15) | potassium channel |
| *hetE* | AFUA_6G07010-07030 | Zn(2)Cys(6), SAM, PH | the same + nephrocystin 3 N-terminal |
| *MAT1-2* | AFUA_3G06160/06170 | MAT alpha 1 HMG-box (MAT1-1 idiomorph) | HMG box (MAT1-2) |

Size and cost of the runs:

| | N = 50 | N = 100 |
|---|---|---|
| candidate genes / regions | 137 / 40 | 140 / 42 |
| kept regions | 26 | 24 |
| wall time (8 CPUs) | 2 h 56 min | 2 h 45 min |
| peak memory | 23 GB | 25 GB |

## Installation

Requirements: Linux, Python ≥ 3.12, and these tools on `PATH`: minimap2,
samtools, bedtools, AUGUSTUS, clinker, NCBI `datasets`, and InterProScan 5
(with Java 11) for the last step.

```bash
git clone https://github.com/zhaoqi-712/balancing-selection-clean-code.git
cd balancing-selection-clean-code
conda env create -f envs/legacy.yml      # Python, minimap2, samtools, bedtools, clinker, datasets
conda env create -f envs/augustus.yml    # AUGUSTUS (separate env to avoid conflicts)
conda activate balsel-legacy
pip install -e .                         # installs the `balsel` command
```

AUGUSTUS must also be on `PATH` (with `AUGUSTUS_CONFIG_PATH` set) when
`balsel` runs; the [user guide](docs/user_guide.md#1-installation) shows how.
InterProScan is installed from the EBI release
(see `scripts/pegasus/install_interproscan.slurm`). Exact solved environments
are in `envs/*.lock.yml`.

**Or with Docker** (all tools except InterProScan, exact versions from the lock files):

```bash
docker build -t balsel .
docker run --rm -u "$(id -u):$(id -g)" -v "$PWD":/work -w /work balsel config/my_species.yml
```

Apptainer/Singularity and mounting InterProScan: [user guide, 1.1](docs/user_guide.md#11-with-docker-or-apptainer).

## Quick start

**Try it first on the example** (about 2 minutes; a window around the *A. fumigatus* MAT1-2 locus and 11
assemblies, built from NCBI by a script; details in [example/README.md](example/README.md)):

```bash
python example/build/make_example.py                    # downloads ~360 MB once, writes ~4 MB of input
bash scripts/run_balsel.sh example/example_config.yml   # expected: one region, MAT1-2-4 and MAT1-2
```

For your own data:

**1. Choose the assemblies**, all of the same species as the reference: either a text file with one NCBI
assembly accession per line, which `balsel` downloads, or a folder of your own FASTA files. You choose the
strains; [`scripts/select_assemblies.py`](docs/user_guide.md#21-assemblies) can draft an accession list
from NCBI metadata for you to check. *N*, the number of assemblies, sets every depth threshold, so remove
near-identical strains and avoid letting one population dominate
([why](docs/method.md#6-known-limitations)).

**2. Write a config** (YAML). With both inputs from NCBI, only these settings are needed:

```yaml
# config/my_species.yml
species: aspergillus_fumigatus         # output folder name
reference_genome: GCF_000002655.1      # RefSeq accession, downloaded with its GFF3 annotation
augustus_species: aspergillus_fumigatus
base_path: /path/to/output             # results go to <base_path>/<species>/
assembly_list: data/accessions/aspergillus_fumigatus_test10.txt
```

Both inputs can also be local files. A switch for each says which, and decides which settings are
needed ([details](docs/parameters.md#1-run-and-input-files)):

```yaml
reference_source: local                # instead of reference_genome
reference_fasta: /data/ref/af293.fna
reference_gff: /data/ref/af293.gff3    # GFF3
assembly_source: local                 # instead of assembly_list
assembly_folder: /data/strains/        # one FASTA file per assembly
```

**3. Check and run:**

```bash
balsel check-config -c config/my_species.yml   # validate and print all settings, with defaults
balsel run -c config/my_species.yml --dry-run  # show which steps would run
balsel run -c config/my_species.yml            # run all 11 steps
balsel run -c config/my_species.yml --from-step regions   # rerun from a step onwards
```

A run can be stopped and started again: each finished step records its settings in
`<base_path>/<species>/.balsel/<step>.json`, and the next run skips the steps whose outputs exist and whose
settings did not change.

For long runs, use [`scripts/run_balsel.sh`](scripts/run_balsel.sh). It works on any Linux machine and, as
the same file, as a SLURM job. It checks that every tool is found before it starts, activates your conda
environment if you name it, and records run time and memory in the run's `logs/` folder:

```bash
# any machine
BALSEL_ENV=balsel-legacy AUGUSTUS_ENV=balsel-augustus INTERPROSCAN_DIR=/path/to/interproscan \
    bash scripts/run_balsel.sh config/my_species.yml [balsel run options]

# SLURM cluster (defaults: 8 CPUs, 80 GB, 24 h; sbatch options override them)
sbatch -A <account> -p <partition> -o logs/%x_%j.out \
    --export=ALL,BALSEL_ENV=balsel-legacy,AUGUSTUS_ENV=balsel-augustus,INTERPROSCAN_DIR=/path/to/interproscan \
    scripts/run_balsel.sh config/my_species.yml [balsel run options]
```

Plan for up to 3 hours on 8 cores and 25 GB of memory (InterProScan) for 11 to 100 *A. fumigatus* genomes;
the [user guide](docs/user_guide.md#34-run-time-and-memory) has the numbers per step.

## Options

Every setting other than those in the quick start has a default, equal to the thesis settings, and a
config lists only what it changes. Unknown keys are rejected, so typos fail before the run starts. The
settings fall into eight groups. Each link goes to a section of the [parameter guide](docs/parameters.md),
which explains the settings of a group together, because they act together: for example, the flank depth
cutoff and the minimum allele group size both decide whether a region is kept.

| group | what you can change | settings |
|---|---|---|
| [Run and input files](docs/parameters.md#1-run-and-input-files) | reference and assemblies from NCBI or from local files, random seed | `reference_source`, `reference_genome`, `reference_fasta`, `reference_gff`, `assembly_source`, `assembly_list`, `assembly_folder`, `seed` |
| [Reference annotation](docs/parameters.md#2-reference-annotation) | which GFF features and attributes are used, AUGUSTUS model and options | `augustus_species`, `annotation.*`, `augustus.*` |
| [Alignment](docs/parameters.md#3-alignment) | minimap2 preset and threads | `alignment.*` |
| [Depth and candidate genes](docs/parameters.md#4-depth-and-candidate-genes) | the depth window that marks a gene as a candidate, merging of nearby candidates | `depth.*`, `candidates.*` |
| [Flanks and allele groups](docs/parameters.md#5-flanks-and-allele-groups) | flank length and depth, how many assemblies must align, how assemblies are grouped by allele | `flanks.*` |
| [Sequences and clinker plots](docs/parameters.md#6-sequences-and-clinker-plots) | how many sequences per group are extracted and plotted, identity cutoffs | `extraction.*`, `clinker.*` |
| [Idiomorph genes and InterPro](docs/parameters.md#7-idiomorph-genes-and-interpro) | InterProScan on or off, databases, options, workers | `interpro.*` |
| [Insertions](docs/parameters.md#8a-insertions) | also find loci where the divergent allele is an insertion relative to the reference (off by default; results in `insertions/`) | `insertions.*` |

Most thresholds are fractions of the number of assemblies N, so the same config works for 11 or 100
genomes; the [threshold table](docs/parameters.md#8-thresholds-in-numbers) shows the numbers. After a
setting changes, a run starts again at the first step that uses it and redoes all later steps
([table](docs/parameters.md#9-which-steps-rerun-after-a-change)).

## Outputs

In `<base_path>/<species>/`. Start with the candidate table, then open the clinker plot and the InterPro
rows of each region; `dropped_candidate_regions.tsv` explains why a region you expected is missing.

| file | content |
|---|---|
| `results/<species>_final_candidates.xlsx` | candidate genes with region, position, depth and overlapping RefSeq genes |
| `results/genomic_region_genes.csv` | per region: RefSeq and AUGUSTUS genes it overlaps |
| `results/dropped_candidate_regions.tsv` | candidate regions that were not kept, with the reason |
| `results/clinker_results/*.html` | synteny plots of each region in both allele groups |
| `results/interpro_annotation.xlsx` | Pfam domains of the idiomorph genes per allele group |
| `go_analysis/all_candidate_genes.txt` | RefSeq genes of all regions (input for GO enrichment) |
| `statistics_data/` | depth histograms and per-gene depth tables |
| `logs/` | run log of every invocation |

## Documentation

| page | read it for |
|---|---|
| [User guide](docs/user_guide.md) | installation, preparing a run, running, resume, SLURM, outputs, troubleshooting |
| [Parameters](docs/parameters.md) | every setting with its default and an example, grouped by pipeline stage, with how related settings work together |
| [Method](docs/method.md) | what is computed, with every rule and threshold, known limitations, changes from the thesis code |
| [Reproducing the runs](docs/reproducing.md) | the exact config, assembly list, commit and environment of every reported run |
| [Changelog](CHANGELOG.md) | changes per version, with the ones that change results marked |

## Reproducibility

- Every reported run is listed in [reproducing.md](docs/reproducing.md) with its config, assembly list
  (with md5), commit and conda environment.
- The random draws of assemblies for plots and InterPro use `seed` (default 42). `balsel` re-executes
  itself with `PYTHONHASHSEED=0`, because set order feeds the draws.
- Directory listings and tool inputs are sorted, so results do not depend on the file system.
- `.balsel/config_used.yml` in each run folder holds the complete settings of that run.

## Tests

```bash
PYTHONHASHSEED=0 pytest tests/unit tests/legacy   # about 15 s
PYTHONHASHSEED=0 pytest tests/e2e                 # about 2-4 min, needs the tools above
```

The end-to-end test runs a synthetic genome set through the real tools with
both `balsel` and the thesis code and compares every output file. GitHub
Actions runs all tests on every push and pull request.

## Repository layout

```
src/balsel/          the package (one module per pipeline stage, cli.py, pipeline.py)
config/              run configurations
data/accessions/     assembly lists used in the test runs
envs/                conda environments and lock files
scripts/             run_balsel.sh, output comparison, assembly selection, SLURM scripts (scripts/pegasus/)
example/             small example: build script, expected checksums, config
tests/               unit, legacy-regression and end-to-end tests
legacy/              the thesis scripts, with documented fixes only
docs/                user guide, method, reproduction guide, and the report of each project phase
.github/workflows/   continuous integration (tests) and the Docker image for releases
Dockerfile           image with both environments (docs/user_guide.md, section 1.1)
CHANGELOG.md         changes per version
CITATION.cff         how to cite
```

## Project status

The clean-up was done in phases, each on its own branch and reviewed before it was merged.

| phase | content | report |
|---|---|---|
| 1 | code review and thesis-to-code mapping | [docs/phase1_code_review](docs/phase1_code_review/README.md) |
| 2 | test run of the original code on 10 *A. fumigatus* genomes, bug log, baseline | [docs/phase2_test_run](docs/phase2_test_run/README.md) |
| 3 | refactor into `balsel` with config, logging, resume and tests | [docs/phase3_refactor](docs/phase3_refactor/README.md) |
| 4 | other species (*N. crassa*, *B. cinerea*, *C. parasitica*), then 50 and 100 *A. fumigatus* genomes | [docs/species_test](docs/species_test/README.md), [docs/phase4_scaling](docs/phase4_scaling/README.md) |
| 5 | release: documentation, parameter guide, new options (local reference, grouping rule), continuous integration (done); licence, v1.0.0 (open) | this page, [changelog](CHANGELOG.md) |

## Citation and credits

If you use this pipeline, please cite the thesis above
([`CITATION.cff`](CITATION.cff)). The original pipeline
was developed in the
[long_term_balancing](https://github.com/BenAuxier/long_term_balancing)
project. It relies on
[minimap2](https://github.com/lh3/minimap2),
[samtools](https://www.htslib.org/),
[bedtools](https://bedtools.readthedocs.io/),
[AUGUSTUS](https://github.com/Gaius-Augustus/Augustus),
[clinker](https://github.com/gamcil/clinker),
[InterProScan](https://www.ebi.ac.uk/interpro/about/interproscan/) and
[NCBI Datasets](https://www.ncbi.nlm.nih.gov/datasets/).

## Licence

Not chosen yet. The code in `legacy/` is copied from the
[long_term_balancing](https://github.com/BenAuxier/long_term_balancing)
repository, which has no licence file, so the licence will be added after it
has been agreed with that repository's owner. Until then, all rights are
reserved by the authors.
