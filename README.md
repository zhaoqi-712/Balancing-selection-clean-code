# balsel: depth-based detection of long-term balancing selection in fungi

[![tests](https://github.com/zhaoqi-712/balancing-selection-clean-code/actions/workflows/tests.yml/badge.svg)](https://github.com/zhaoqi-712/balancing-selection-clean-code/actions/workflows/tests.yml)

`balsel` finds genomic regions that are likely maintained by **long-term
balancing selection** in a fungal species. Such loci (for example mating-type
idiomorphs and heterokaryon-incompatibility genes) carry alleles so divergent
that SNP-based scans miss them: the alternative alleles simply do not align.
`balsel` uses this property directly. It aligns many genomes of one species to
a reference and looks for genes that only part of the population aligns to,
with conserved flanking genes on both sides.

This repository is the cleaned-up, tested and refactored version of the
pipeline from the MSc thesis

> Zhaoqi Leng (2026). *Genome-wide depth-based identification of long-term
> balancing selection in fungi reveals its unexplored genomic features.*
> MSc thesis, Wageningen University.

The original thesis scripts are in
[BenAuxier/long_term_balancing](https://github.com/BenAuxier/long_term_balancing/tree/main/extract_allele/Scripts/input_merged_region)
and are kept here, unchanged except for documented bug fixes, in
[`legacy/`](legacy/README.md).

## Documentation

| page | for |
|---|---|
| [User guide](docs/user_guide.md) | installation, configuration reference, running, resume, SLURM, outputs, troubleshooting |
| [Parameters](docs/parameters.md) | every setting, grouped by pipeline stage, with how related settings work together |
| [Method](docs/method.md) | what is computed, with every rule and threshold, known limitations, changes from the thesis code |
| [Reproducing the runs](docs/reproducing.md) | the exact config, assembly list, commit and environment of every reported run |
| [Changelog](CHANGELOG.md) | changes per version, with the ones that change results marked |

## How it works

```
NCBI assemblies ──► minimap2 ──► depth per gene ──► intermediate-depth genes ──► candidate regions
   + RefSeq                         (AUGUSTUS                                         │
   reference                         annotation)            flanks conserved? two allele groups?
                                                                                      ▼
            InterPro domains ◄── idiomorph proteins ◄── clinker comparisons ◄── final candidates
```

1. **download**: assemblies and the RefSeq reference (genome and GFF) from NCBI.
2. **align**: minimap2 (`asm5`) alignment of every assembly to the reference.
3. **annotate_reference**: AUGUSTUS gene prediction on the reference.
4. **depth**: alignment depth per gene. Genes covered by 20-80 % of the
   assemblies (intermediate depth) are candidates.
5. **regions**: neighbouring candidate genes are merged into regions. A region
   is kept when its 5 upstream and 5 downstream flank genes are aligned in the
   assemblies and the assemblies split into a reference-like allele group and
   a divergent allele group. Every dropped region is listed with the reason.
6. **tables**: result tables (genes per region, RefSeq genes, depth statistics,
   GO input list).
7. **sequences** / 8. **clinker_plots**: the region and its flanks are
   extracted from a sample of assemblies of each allele group, annotated with
   AUGUSTUS, and compared with clinker (HTML synteny plots).
9. **interpro_sequences** / 10. **clinker_data** / 11. **interpro**: the genes
   between conserved anchor genes are taken as idiomorph proteins and
   annotated with InterProScan (Pfam).

## Installation

Requirements: Linux, Python ≥ 3.12, and these tools on `PATH`: minimap2,
samtools, bedtools, AUGUSTUS, clinker, NCBI `datasets`, and InterProScan 5
(with Java 11) for the last step.

```bash
git clone https://github.com/zhaoqi-712/balancing-selection-clean-code.git
cd balancing-selection-clean-code
conda env create -f envs/legacy.yml      # Python, minimap2, samtools, bedtools, clinker, datasets, Java
conda env create -f envs/augustus.yml    # AUGUSTUS (separate env to avoid conflicts)
conda activate balsel-legacy
pip install -e .                         # installs the `balsel` command
```

AUGUSTUS must also be on `PATH` (with `AUGUSTUS_CONFIG_PATH` set) when
`balsel` runs; the [user guide](docs/user_guide.md#1-installation) shows how.
InterProScan is installed from the EBI release
(see `scripts/pegasus/install_interproscan.slurm`). Exact solved environments
are in `envs/*.lock.yml`.

## Quick start

A run needs a short YAML config and a list of assembly accessions:

```yaml
# config/my_species.yml
species: aspergillus_fumigatus         # output folder name
reference_genome: GCF_000002655.1      # RefSeq assembly with a GFF annotation
augustus_species: aspergillus_fumigatus
base_path: /path/to/output             # results go to <base_path>/<species>/
assembly_list: data/accessions/aspergillus_fumigatus_test10.txt
```

```bash
balsel check-config -c config/my_species.yml   # validate and print all settings
balsel run -c config/my_species.yml            # run all 11 steps
balsel run -c config/my_species.yml --dry-run  # show which steps would run
balsel run -c config/my_species.yml --from-step regions   # rerun from a step
balsel steps                                   # list the steps
```

Runs resume: each finished step records its settings in
`<output>/.balsel/<step>.json`, and a new run skips steps whose outputs exist
and whose settings did not change. Every other setting has a default; see
[Options](#options) below.

On a SLURM cluster:

```bash
sbatch -A <account> -p <partition> -o logs/%x_%j.out \
    scripts/pegasus/run_balsel.slurm config/my_species.yml [balsel run options]
```

A run with 11 *A. fumigatus* genomes takes about 1 h 50 min on 8 cores and
peaks at about 25 GB of memory (InterProScan). With 50 or 100 genomes the
whole run takes about 3 hours; see the
[user guide](docs/user_guide.md#34-run-time-and-memory) for more numbers.

Before a run, check the assembly list: every assembly must be the same
species as the reference, and near-identical strains or a dominant
population distort the depth signal ([method](docs/method.md#5-known-limitations)).

## Options

Only `species`, `reference_genome`, `augustus_species` and `base_path` are required, and `assembly_list` is
usually given too. Everything else has a default equal to the
thesis settings, and a config lists only what it changes. The settings fall into these groups; each link
goes to a section of the [parameter guide](docs/parameters.md), which explains the settings of a group
together, because they act together (for example the flank depth cutoff and the allele group size both
decide whether a region is kept).

| group | what you can change | settings |
|---|---|---|
| [Run and input files](docs/parameters.md#1-run-and-input-files) | reference from NCBI or local FASTA + GFF3, your own assembly list, random seed | `reference_genome`, `reference_fasta`, `reference_gff`, `assembly_list`, `seed` |
| [Reference annotation](docs/parameters.md#2-reference-annotation) | which GFF features and attributes are used, AUGUSTUS model and options | `augustus_species`, `annotation.*`, `augustus.*` |
| [Alignment](docs/parameters.md#3-alignment) | minimap2 preset and threads | `alignment.*` |
| [Depth and candidate genes](docs/parameters.md#4-depth-and-candidate-genes) | the depth window that marks a gene as a candidate, merging of nearby candidates | `depth.*`, `candidates.*` |
| [Flanks and allele groups](docs/parameters.md#5-flanks-and-allele-groups) | flank length and depth, how many assemblies must align, how assemblies are grouped by allele | `flanks.*` |
| [Sequences and clinker plots](docs/parameters.md#6-sequences-and-clinker-plots) | how many sequences per group are extracted and plotted, identity cutoffs | `extraction.*`, `clinker.*` |
| [Idiomorph genes and InterPro](docs/parameters.md#7-idiomorph-genes-and-interpro) | InterProScan on or off, databases, options, workers | `interpro.*` |

Most thresholds are fractions of the number of assemblies N, so the same config works for 11 or 100
genomes; the [threshold table](docs/parameters.md#8-thresholds-in-numbers) shows the numbers. Changing a
setting reruns only the steps that use it
([table](docs/parameters.md#9-which-steps-rerun-after-a-change)).

## Main outputs

In `<base_path>/<species>/`:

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

## Reproducibility

- The random draws of assemblies for plots and InterPro use `seed` (default
  42). `balsel` re-executes itself with `PYTHONHASHSEED=0`, because set order
  feeds the draws.
- Directory listings and tool inputs are sorted, so results do not depend on
  the file system.
- The phase 3 refactor reproduces the thesis code's results file by file on
  the 10-genome *A. fumigatus* test set, apart from the documented fixes
  ([details](docs/phase3_refactor/README.md)).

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
scripts/             output comparison, assembly selection, SLURM scripts (scripts/pegasus/)
tests/               unit, legacy-regression and end-to-end tests
legacy/              the thesis scripts, with documented fixes only
docs/                user guide, method, reproduction guide, and the report of each project phase
.github/workflows/   continuous integration (tests)
CHANGELOG.md         changes per version
CITATION.cff         how to cite
```

## Project status

The clean-up is done in phases, each on its own branch and reviewed before it
is merged.

| phase | content | report |
|---|---|---|
| 1 | code review and thesis-to-code mapping | [docs/phase1_code_review](docs/phase1_code_review/README.md) |
| 2 | test run of the original code on 10 *A. fumigatus* genomes, bug log, baseline | [docs/phase2_test_run](docs/phase2_test_run/README.md) |
| 3 | refactor into `balsel` with config, logging, resume and tests | [docs/phase3_refactor](docs/phase3_refactor/README.md) |
| 4 | other species (*N. crassa*, *B. cinerea*, *C. parasitica*), then 50 and 100 *A. fumigatus* genomes | [docs/species_test](docs/species_test/README.md), [docs/phase4_scaling](docs/phase4_scaling/README.md) |
| 5 | release: documentation, changelog, continuous integration (done); licence, v1.0.0 (open) | this page |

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
