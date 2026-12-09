# User guide

This guide explains how to install `balsel`, prepare a run, run it locally or on a SLURM cluster, and read
the outputs. The method itself is described in [method.md](method.md); the exact commands behind every
run reported in this repository are in [reproducing.md](reproducing.md).

## 1. Installation

`balsel` is a Python package that drives external bioinformatics tools. It needs Linux (x86-64), Python
3.12 or newer, and these programs on `PATH`:

| tool | used in step | tested version |
|---|---|---|
| NCBI `datasets` | download | 18.42.0 |
| minimap2 | align | see `envs/legacy.lock.yml` |
| samtools | align, sequences | see `envs/legacy.lock.yml` |
| bedtools | depth | see `envs/legacy.lock.yml` |
| AUGUSTUS | annotate_reference, sequences, interpro_sequences | 3.5.0 |
| clinker | clinker_plots, clinker_data | see `envs/legacy.lock.yml` |
| InterProScan 5 + Java 11 | interpro (optional) | 5.78-109.0 |

AUGUSTUS is kept in its own environment because its Perl and Boost dependencies conflict with a recent
Python.

```bash
git clone https://github.com/zhaoqi-712/balancing-selection-clean-code.git
cd balancing-selection-clean-code

# main environment: Python, minimap2, samtools, bedtools, clinker, datasets, Java
conda env create -f envs/legacy.yml          # or: micromamba create -f envs/legacy.yml
# AUGUSTUS in a separate environment
conda env create -f envs/augustus.yml

conda activate balsel-legacy
pip install -e .                             # installs the `balsel` command

# make AUGUSTUS visible from the main environment
AUG_PREFIX=$(conda env list | awk '$1=="balsel-augustus"{print $NF}')
export PATH="$PATH:$AUG_PREFIX/bin"
export AUGUSTUS_CONFIG_PATH="$AUG_PREFIX/config"

balsel --version
```

For a bit-for-bit copy of the environments used for the reported runs, create them from the lock files
instead: `conda env create -f envs/legacy.lock.yml` and `conda env create -f envs/augustus.lock.yml`.
On a host with AVX-512, solve the AUGUSTUS environment with `CONDA_OVERRIDE_ARCHSPEC=x86_64_v3` (see
`scripts/pegasus/setup_env.sh`).

InterProScan is not on conda. Download the EBI release and put `interproscan.sh` on `PATH`; the script
`scripts/pegasus/install_interproscan.slurm` shows the steps. Without InterProScan, set
`interpro: {enabled: false}` and the last three steps are skipped.

On the GWU Pegasus cluster, `scripts/pegasus/setup_env.sh` creates both environments, and
`scripts/pegasus/common.sh` puts AUGUSTUS and InterProScan on `PATH` inside jobs.

### 1.1 With Docker or Apptainer

The `Dockerfile` at the repository root builds one image with both environments, made from the lock
files (the exact versions of the reported runs), and `balsel` itself. Its entry point is
`scripts/run_balsel.sh`, so the arguments are the same as in [3.3](#33-run-script-for-any-machine-or-slurm).
InterProScan is not in the image (it needs about 15 GB of data); mount it at `/opt/interproscan` or set
`interpro: {enabled: false}`.

```bash
# build once (about 4 GB, a few minutes)
docker build -t balsel .

# run from the folder that holds the config and the inputs; outputs go where the config says
docker run --rm -u "$(id -u):$(id -g)" -v "$PWD":/work -w /work balsel example/example_config.yml

# with InterProScan
docker run --rm -u "$(id -u):$(id -g)" -v "$PWD":/work -w /work \
    -v /path/to/interproscan-5.78-109.0:/opt/interproscan balsel config/my_species.yml
```

Released versions are also published as `ghcr.io/zhaoqi-712/balsel:<version>`
(`.github/workflows/docker.yml`), so `docker pull ghcr.io/zhaoqi-712/balsel:<version>` replaces the build.
On clusters without Docker, Apptainer (Singularity) runs the same image:

```bash
apptainer pull balsel.sif docker://ghcr.io/zhaoqi-712/balsel:<version>
apptainer run --bind /path/to/interproscan-5.78-109.0:/opt/interproscan balsel.sif config/my_species.yml
```

The image is tested with the end-to-end test (`tests/e2e`) and the example data. The AUGUSTUS build needs
a CPU with AVX2 (x86-64-v3). Inside the container `/usr/bin/time` is not available, so the run log has no
`time_v_<job>.txt`; the SLURM accounting still records run time and memory.

## 2. Prepare a run

A run needs the assemblies (an accession list to download, or a folder of FASTA files) and a YAML
configuration.

### 2.1 Assemblies

**From NCBI** (`assembly_source: ncbi`, the default): a text file with one NCBI assembly accession per line
(`GCA_...` or `GCF_...`), given as `assembly_list`, for example
[`data/accessions/aspergillus_fumigatus_test10.txt`](../data/accessions/aspergillus_fumigatus_test10.txt).
The list is written by hand: `balsel` never chooses assemblies itself, so the list file fully defines the
input genomes (its md5 is part of the resume fingerprint). `scripts/select_assemblies.py` is an optional
helper that drafts such a list from NCBI metadata. It ranks assemblies by assembly
level and then contig N50, and drops assemblies without a strain name, assemblies NCBI flags as atypical,
duplicate strains and the reference strain:

```bash
datasets summary genome taxon "Aspergillus fumigatus" --as-json-lines > af_report.jsonl
python scripts/select_assemblies.py af_report.jsonl --n 49 \
    --exclude-strain Af293 --exclude-accession GCF_000002655.1 --exclude-accession GCA_000002655.1 \
    --add-accession GCA_000002655.1 \
    --table selection.tsv --list my_list.txt
python scripts/select_assemblies.py --help     # all options
```

**From a local folder** (`assembly_source: local`): a folder with one FASTA file per assembly (`.fna`,
`.fa`, `.fasta` or `.fas`, optionally `.gz`), given as `assembly_folder`. The files are numbered
`LOC_000001.1`, `LOC_000002.1`, ... in name order; these IDs appear in the results, and
`genome_accessions/local_assemblies.tsv` in the run folder says which file each ID is.

**Own annotations (optional).** If some assemblies already have a gene annotation (GFF3 or GTF), set
`assembly_annotation.enabled: true` with a `table` (assembly, annotation file) or a `folder` of files named
after the assemblies. Those assemblies then show their own genes in the clinker plots and InterPro instead
of AUGUSTUS predictions; the others still get AUGUSTUS. See the
[parameter guide](parameters.md#61-assemblies-with-their-own-annotation-assembly_annotation).

In both cases N, the number of assemblies, sets all depth thresholds, so every assembly should be the same
species as the reference. Check the selection before running (see [method.md, section 6](method.md#6-known-limitations)): remove
near-identical strains (clones, serial isolates), look for assemblies that are much shorter or longer than
the reference, and watch for a few BioProjects dominating the list.

### 2.2 Configuration

Three settings are always required: `species`, `augustus_species` and `base_path`. Then two switches say
where the inputs come from, and each switch decides which other settings are needed:

| input | `ncbi` (default): download by ID | `local`: files on disk |
|---|---|---|
| reference: `reference_source` | `reference_genome`: RefSeq accession (required) | `reference_fasta` and `reference_gff`: paths (required); `reference_genome`: optional short name |
| assemblies: `assembly_source` | `assembly_list`: path to the accession list | `assembly_folder`: path to the folder of FASTA files |

A setting of the other source (for example `reference_fasta` while `reference_source` is `ncbi`) stops the
run with a message that names the switch to change.

```yaml
species: aspergillus_fumigatus          # output folder name
augustus_species: aspergillus_fumigatus # AUGUSTUS species model (augustus --species=help)
base_path: /path/to/output              # results go to <base_path>/<species>/

# reference from NCBI (the default) ...
reference_genome: GCF_000002655.1       # RefSeq assembly with a GFF3 annotation
# ... or from local files
# reference_source: local
# reference_fasta: /path/to/genome.fna
# reference_gff: /path/to/annotation.gff3  # GFF3; CDS features need annotation.id_label_ref and annotation.protein_id_label

# assemblies from NCBI (the default) ...
assembly_list: data/accessions/aspergillus_fumigatus_test10.txt
# ... or from a local folder
# assembly_source: local
# assembly_folder: /path/to/assemblies/
```

A local reference is copied into the run folder under the names a download would use; the run stops if
its GFF names none of the FASTA's sequences. The [parameter guide](parameters.md#1-run-and-input-files) has
the details and all four combinations.

Every other setting has a default in
[`src/balsel/default_config.yml`](../src/balsel/default_config.yml). The defaults equal the settings of
the thesis. A config only lists what it changes, and unknown keys are rejected, so typos fail early.
Relative paths are relative to the directory `balsel` is started from.

`balsel check-config -c my.yml` validates a config and prints the complete settings.

Every setting, with its default, an example value and what raising or lowering it does, is in the
[parameter guide](parameters.md), grouped by the pipeline stage that uses it. In short:

- [run and input files](parameters.md#1-run-and-input-files): reference from NCBI or local files, assembly list, seed;
- [reference annotation](parameters.md#2-reference-annotation): GFF feature types and attributes, AUGUSTUS options;
- [alignment](parameters.md#3-alignment): minimap2 preset and threads;
- [depth and candidate genes](parameters.md#4-depth-and-candidate-genes): depth window lo·N to hi·N, gene length, merging;
- [flanks and allele groups](parameters.md#5-flanks-and-allele-groups): k flank genes, flank depth f·N, grouping rule, group size g·N;
- [sequences and clinker plots](parameters.md#6-sequences-and-clinker-plots): m and s assemblies per group, identity cut-offs;
- [idiomorph genes and InterPro](parameters.md#7-idiomorph-genes-and-interpro): anchor rules, databases, InterProScan options.

## 3. Run

```bash
balsel steps                                     # list the 11 steps
balsel run -c my.yml --dry-run                   # show which steps would run, and why
balsel run -c my.yml                             # run (or resume) the whole pipeline
balsel run -c my.yml --to-step tables            # stop after a step
balsel run -c my.yml --from-step regions         # rerun from a step (earlier steps must be done)
balsel run -c my.yml --force                     # rerun everything
```

### 3.1 Steps

| # | step | what it does | main outputs |
|---:|---|---|---|
| 1 | `download` | assemblies and the reference genome and GFF from NCBI | `genome_assemblies/`, `reference_genome/` |
| 2 | `align` | minimap2 alignment of every assembly to the reference, one sorted BAM | `alignment/` |
| 3 | `annotate_reference` | AUGUSTUS on the reference (GFF and GFF3), filtered annotations | `reference_genome/*_AUGUSTUS.gff*` |
| 4 | `depth` | depth per base, mean depth per gene, intermediate-depth stretches | `depth_calculation/` |
| 5 | `regions` | candidate genes, merged regions, flank and allele-group checks | `temp/candidate_data_summary.json`, `results/dropped_candidate_regions.tsv` |
| 6 | `tables` | result tables and statistics | `results/*_final_candidates.xlsx`, `results/genomic_region_genes.csv`, `go_analysis/`, `statistics_data/` |
| 7 | `sequences` | region sequences of drawn assemblies + AUGUSTUS, for plots | `extract_sequences/clinker_visualization/` |
| 8 | `clinker_plots` | clinker synteny plots | `results/clinker_results/*.html` |
| 9 | `interpro_sequences` | more assemblies for InterPro | `extract_sequences/clinker_interpro/` |
| 10 | `clinker_data` | clinker comparison tables | `interpro_analysis/clinker_comparison/` |
| 11 | `interpro` | idiomorph proteins and their Pfam domains | `results/interpro_annotation.xlsx` |
| 12 | `insertion_sites` | insertions relative to the reference: breakpoints and sites (only with `insertions.enabled`) | `insertions/insertion_calculation/` |
| 13 | `insertion_regions` | sites in the depth window, flank and allele-group checks | `insertions/temp/`, `insertions/results/dropped_candidate_regions.tsv` |
| 14 | `insertion_tables` | result tables | `insertions/results/<species>_final_insertions.xlsx`, `insertions/statistics_data/` |
| 15-19 | `insertion_sequences` ... `insertion_interpro` | steps 7-11 on the insertion regions | under `insertions/` |

All paths are under `<base_path>/<species>/`.

### 3.2 Resume

When a step finishes, `balsel` writes `<base_path>/<species>/.balsel/<step>.json` with a fingerprint of
the settings the step depends on, its run time and the `balsel` version. Input files (the assembly list,
a local reference) count by content (md5), not by path, so the same file reached through another path,
such as `/scratch/...` and `/gpfs/.../scratch/...`, does not trigger a rerun. Fingerprints written by
earlier versions (which also held the assembly list path, and lacked the settings added since) are still
accepted while those newer settings keep their defaults, so the reported runs can be resumed. Those older
fingerprints contain the assembly list's full path, so the first resume must use the same path (run from the
original folder, or give `assembly_list` as the original absolute path); that run rewrites the state files
with current fingerprints, and after it the path no longer matters. On the next run a step is skipped when that file exists, the fingerprint matches and its outputs
exist. As soon as one step runs, all later steps run too. The settings of each run are saved in
`.balsel/config_used.yml`.

The fingerprint covers settings, not code. After changing the code, rerun from the first affected step
with `--from-step`.

### 3.3 Run script for any machine or SLURM

[`scripts/run_balsel.sh`](../scripts/run_balsel.sh) runs `balsel` on any Linux machine, and the same file
can be submitted to SLURM. Run or submit it from the repository root:

```bash
# directly (workstation, server, interactive node)
bash scripts/run_balsel.sh config/my.yml [balsel run options]

# as a SLURM job
sbatch -A <account> -p <partition> -o logs/%x_%j.out \
    scripts/run_balsel.sh config/my.yml [balsel run options]
```

Before the run starts, the script:

1. activates the environment named in `BALSEL_ENV` (with micromamba, mamba or conda), adds the `bin/`
   of `AUGUSTUS_ENV` to `PATH` and sets `AUGUSTUS_CONFIG_PATH` from it, and adds `INTERPROSCAN_DIR` to
   `PATH`; with none of these set it uses what is already on `PATH`;
2. checks that python (with balsel's packages), minimap2, samtools, bedtools, AUGUSTUS, clinker and
   `datasets` are found, and InterProScan when `interpro.enabled` is true, and stops with a list of what
   is missing;
3. logs the host, git commit and `balsel` version.

It then runs `balsel run`, writes `/usr/bin/time -v` output to the run's `logs/time_v_<job>.txt`, and, in a
SLURM job, prints the `sacct` summary. Its exit status is that of `balsel`.

Pass the variables to a SLURM job with `--export`, for example
`sbatch --export=ALL,BALSEL_ENV=balsel-legacy,AUGUSTUS_ENV=balsel-augustus ...`. The SLURM defaults
(1 node, 8 CPUs, 80 GB, 24 h) are `#SBATCH` lines at the top of the script; options given to `sbatch`
override them. The `download` step needs internet access; if the compute nodes have none, run
`--to-step download` on a node that has, then the rest as a job.

`scripts/pegasus/run_balsel.slurm` is the Pegasus version that produced the reported runs; it takes its
environment from `scripts/pegasus/common.sh`.

### 3.4 Run time and memory

Measured on Pegasus with 8 CPUs (A. *fumigatus*, 29 Mb genome):

| run | N | wall time | peak memory |
|---|---:|---|---|
| all 11 steps | 11 | 1 h 48 min | 25 GB (InterProScan) |
| all 11 steps, *C. parasitica* | 21 | 2 h 40 min | 26 GB |
| all 11 steps, *B. cinerea* (42 Mb) | 21 | 6 h 40 min | 28 GB |
| all 11 steps | 50 | 2 h 56 min | 23 GB (2.4 GB up to `tables`) |
| all 11 steps | 100 | 2 h 45 min | 25 GB (2.4 GB up to `tables`) |

AUGUSTUS on the reference takes about 45 minutes regardless of N. The steps after `tables` scale with
the number of kept regions; most of that time is AUGUSTUS on the extracted sequences and InterProScan.
To shorten it, set `augustus.workers` to the number of CPUs of the job (and `interpro.workers` to
what the memory allows, about 15 GB each). These settings only change how many runs happen at the same
time, not the results, and a finished run is not redone when they change.
On the 11 *A. fumigatus* genomes with 8 CPUs, `augustus.workers: 8` cut
`sequences` from 1513 to 306 s and `interpro_sequences` from 340 to 70 s, with every output file identical
to the run with 1 (SLURM job 139035511).
Disk use is about 4.7 GB for N = 50 and 6.5 GB for N = 100. The number of assemblies drawn per allele
group for the plots and InterPro (*m* and *s*, default 7 and 15) does not depend on N, so N mainly affects
`download` and `align`.

## 4. Outputs

| file | content |
|---|---|
| `results/<species>_final_candidates.xlsx` | one row per candidate gene in a kept region: region, position, mean depth, depth ratio, overlapping RefSeq genes |
| `results/genomic_region_genes.csv` | per kept region: the RefSeq and AUGUSTUS genes it overlaps |
| `results/dropped_candidate_regions.tsv` | every candidate region that was not kept, with the reason and the numbers behind it |
| `extract_sequences/*/annotation_sources.tsv` | with `assembly_annotation.enabled`: whether each extracted region's genes come from the assembly's own annotation or from AUGUSTUS |
| `results/clinker_results/<region>_plot.html` | gene order of the region in the reference and in drawn assemblies of both groups |
| `results/interpro_annotation.xlsx` | Pfam domains of the idiomorph genes per region and allele group |
| `go_analysis/all_candidate_genes.txt` | RefSeq genes of all kept regions, as input for GO enrichment |
| `statistics_data/` | depth histogram and per-gene depth tables |
| `temp/candidate_data_summary.json` | everything the `regions` step found: flank windows, allele groups, flank coordinates in each assembly |
| `logs/balsel_<time>.log` | log of every run |
| `insertions/` | with `insertions.enabled`: the insertion analysis, same layout as above; `insertions/results/<species>_final_insertions.xlsx` has one row per kept insertion region (site, reference and insertion assemblies, insertion lengths, group sizes) and `insertions/insertion_calculation/insertion_sites.tsv` lists every site |

Reasons in `dropped_candidate_regions.tsv`:

| reason | meaning |
|---|---|
| `at sequence end` | no flank gene on one side (region at the end of a contig or chromosome) |
| `flank depth` | mean flank depth below `min_depth_fraction` × N on both sides (with `depth_rule: both`: on at least one side) |
| `empty allele group` | no assembly with usable flanks in one of the two groups |
| `too few assemblies` | fewer than 0.3 × N assemblies with usable flanks |
| `small allele group` | one group has fewer than `min_group_fraction` × N assemblies |
| `same region as another site` | insertion analysis only: another site gives the same region and was kept |

## 5. Troubleshooting

| symptom | cause and fix |
|---|---|
| `configuration error: unknown setting` | a typo or a key that does not exist; compare with `default_config.yml` |
| `cannot start at '<step>'` | an earlier step is not done or its settings changed; run without `--from-step` |
| download fails | no internet on the node, or an accession that NCBI suppressed; check `logs/` |
| `samtools quickcheck` fails after `align` | the BAM is incomplete (for example a job was killed); rerun with `--from-step align` |
| AUGUSTUS: unknown species | check `augustus --species=help` and `AUGUSTUS_CONFIG_PATH` |
| `no '<type>' features ...; check annotation.type_ref` | the GFF has no features of that type; the message lists the types it has |
| `none of the ... features has a '<attribute>' attribute` | `annotation.id_label_ref` does not exist in the RefSeq GFF; pick an attribute from its 9th column |
| InterProScan "Lookup version check failed" | harmless: the online lookup service runs another version, so the local analysis is used |
| very many candidate regions | usually population structure or misassigned assemblies, see [method.md](method.md#6-known-limitations) |

## 6. Tests

```bash
PYTHONHASHSEED=0 pytest tests/unit tests/legacy   # about 15 s, no external tools needed
PYTHONHASHSEED=0 pytest tests/e2e                 # 2-4 min; needs minimap2, samtools, bedtools, AUGUSTUS, clinker
```

The end-to-end test runs a synthetic genome set through both `balsel` and the thesis code (`legacy/`) and
compares every output file. GitHub Actions runs both on every push and pull request
(`.github/workflows/tests.yml`).
