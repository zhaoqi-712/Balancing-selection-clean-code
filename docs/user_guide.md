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

## 2. Prepare a run

A run needs two files: a list of assembly accessions and a YAML configuration.

### 2.1 Assembly list

A text file with one NCBI assembly accession per line (`GCA_...` or `GCF_...`), for example
[`data/accessions/aspergillus_fumigatus_test10.txt`](../data/accessions/aspergillus_fumigatus_test10.txt).
The number of lines is N, which sets all depth thresholds, so every assembly should be the same species
as the reference.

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

Check the selection before running (see [method.md, section 5](method.md#5-known-limitations)): remove
near-identical strains (clones, serial isolates), look for assemblies that are much shorter or longer than
the reference, and watch for a few BioProjects dominating the list.

### 2.2 Configuration

Four settings are required, and `assembly_list` is usually given too:

```yaml
species: aspergillus_fumigatus          # output folder name
reference_genome: GCF_000002655.1       # RefSeq assembly with a GFF annotation
augustus_species: aspergillus_fumigatus # AUGUSTUS species model (augustus --species=help)
base_path: /path/to/output              # results go to <base_path>/<species>/
assembly_list: data/accessions/aspergillus_fumigatus_test10.txt
```

The reference can come from NCBI or from local files:

```yaml
# (a) download: a RefSeq accession with a GFF annotation
reference_genome: GCF_000002655.1

# (b) local files: reference_genome is then only a short name used in file names
reference_genome: af293_custom
reference_fasta: /path/to/genome.fna
reference_gff: /path/to/annotation.gff3   # GFF3; CDS features need annotation.id_label_ref and annotation.protein_id_label
```

Give `reference_fasta` and `reference_gff` together. The run stops if the GFF names none of the FASTA's
sequences. Local files are copied into the run folder under the same names a download would use. The
assemblies themselves are always downloaded with `datasets` from the accession list.

Every other setting has a default in
[`src/balsel/default_config.yml`](../src/balsel/default_config.yml). The defaults equal the settings of
the thesis. A config only lists what it changes, and unknown keys are rejected, so typos fail early.
Relative paths are relative to the directory `balsel` is started from.

`balsel check-config -c my.yml` validates a config and prints the complete settings.

The table below lists every setting in one line. The [parameter guide](parameters.md) explains them in
groups, with how related settings work together and what raising or lowering a value does.

| setting | default | meaning |
|---|---|---|
| `reference_fasta` / `reference_gff` | none | local reference genome and GFF3 annotation instead of a download |
| `seed` | 42 | seed for the random draws of assemblies for clinker and InterPro |
| `annotation.type_ref` | `mRNA` | GFF feature type used from the RefSeq annotation; the run stops if the GFF has none |
| `annotation.type_augustus` | `transcript` | GFF feature type used from the AUGUSTUS annotation; the run stops if there is none |
| `annotation.id_label_ref` | `locus_tag` | attribute that names a RefSeq gene; the run stops if no feature has it |
| `annotation.protein_id_label` | `protein_id` | attribute of the reference CDS features that holds the protein ID |
| `annotation.key_words` | none | optional words a kept GFF line must contain |
| `alignment.minimap2_preset` | `asm5` | minimap2 preset (about 5 % divergence accepted) |
| `alignment.minimap2_threads` | minimap2 default | threads for minimap2 (does not change results) |
| `depth.lower_fraction` / `upper_fraction` | 0.2 / 0.8 | intermediate depth window, as a fraction of N |
| `depth.merge_distance` | 2 | gap (bp) bridged when joining intermediate-depth bases |
| `depth.min_region_length` | 200 | minimum length (bp) of an intermediate-depth stretch |
| `candidates.min_gene_length` | 300 | minimum candidate gene length (bp) |
| `candidates.min_overlap` | 100 | bases of the gene inside intermediate-depth stretches |
| `candidates.merge_rank_distance` | 2 | candidate genes at most this many genes apart form one region |
| `flanks.upstream_genes` / `downstream_genes` | 5 / 5 | flank genes on each side |
| `flanks.min_depth_fraction` | 0.2 | mean depth of the flank genes must be ≥ this × N |
| `flanks.depth_rule` | `either` | `either`: one side must reach `min_depth_fraction` (thesis code); `both`: both sides must |
| `flanks.min_alignment_fraction` | 0.3 | assemblies with usable flanks on both sides ≥ this × N |
| `flanks.min_group_fraction` | 0.1 | each allele group ≥ this × N (thesis code: `min_alignment_fraction` / 3) |
| `flanks.max_interval_difference_pct` | 250 | allowed difference of the flank-to-flank distance from the reference (%) |
| `flanks.min_read_length_fraction` | 0.9 | an alignment must span ≥ 90 % of the interval on the assembly |
| `flanks.group_by` | `region` | reference allele group: `region` = one alignment covers the whole candidate region (thesis code); `coverage` = the assembly's alignments together cover ≥ `group_min_coverage` of it, so split alignments count |
| `flanks.group_min_coverage` | 0.9 | coverage needed with `group_by: coverage` |
| `extraction.extend` | 5000 | bp added on both sides of the extracted sequences |
| `extraction.assemblies_visualization` | 7 | assemblies drawn per allele group for the clinker plots |
| `extraction.assemblies_interpro` | 15 | assemblies per allele group in total for InterPro |
| `clinker.identity_visualization` / `identity_data` | 0.3 / 0.01 | clinker identity cut-offs for plots and tables |
| `interpro.enabled` | true | run steps 9-11: `interpro_sequences` (more assemblies + AUGUSTUS), `clinker_data` (pairwise clinker tables) and `interpro` (idiomorph genes between conserved anchors, InterProScan, `interpro_annotation.xlsx`); with `false` the run ends after the clinker plots |
| `interpro.applications` | `[Pfam]` | InterProScan applications |
| `interpro.workers` | 4 | parallel InterProScan runs, each up to about 15 GB (does not change results) |
| `interpro.high_threshold` / `basic_threshold` / `ratio_threshold` | 0.85 / 0.4 / 0.6 | conserved-anchor rules for finding idiomorph genes |
| `interpro.max_reference_gene_tries` | 4 | genes tried on each side to find a conserved anchor |
| `interpro.extra_args` | `[--goterms]` | extra InterProScan options, e.g. `[--goterms, -dp]` (`-dp` skips the online lookup); `-f tsv -t p -i -appl -b` are set by `balsel` |
| `augustus.parallel_reference_runs` | true | run the two reference AUGUSTUS runs at the same time |
| `augustus.extra_args` | `[]` | extra AUGUSTUS options for every run, e.g. `[--genemodel=complete]`; `--species` and `--gff3` are set by `balsel` |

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

All paths are under `<base_path>/<species>/`.

### 3.2 Resume

When a step finishes, `balsel` writes `<base_path>/<species>/.balsel/<step>.json` with a fingerprint of
the settings the step depends on, its run time and the `balsel` version. Input files (the assembly list,
a local reference) count by content (md5), not by path, so the same file reached through another path,
such as `/scratch/...` and `/gpfs/.../scratch/...`, does not trigger a rerun. Fingerprints written by
earlier versions, which also held the assembly list path, are still accepted. On the next run a step is skipped when that file exists, the fingerprint matches and its outputs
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
| all 11 steps | 50 | 2 h 56 min | 23 GB (2.4 GB up to `tables`) |
| all 11 steps | 100 | 2 h 45 min | 25 GB (2.4 GB up to `tables`) |

AUGUSTUS on the reference takes about 45 minutes regardless of N. The steps after `tables` scale with
the number of kept regions; most of that time is AUGUSTUS on the extracted sequences and InterProScan.
Disk use is about 4.7 GB for N = 50 and 6.5 GB for N = 100. The number of assemblies drawn per allele
group for the plots and InterPro is fixed, so N mainly affects `download` and `align`.

## 4. Outputs

| file | content |
|---|---|
| `results/<species>_final_candidates.xlsx` | one row per candidate gene in a kept region: region, position, mean depth, depth ratio, overlapping RefSeq genes |
| `results/genomic_region_genes.csv` | per kept region: the RefSeq and AUGUSTUS genes it overlaps |
| `results/dropped_candidate_regions.tsv` | every candidate region that was not kept, with the reason and the numbers behind it |
| `results/clinker_results/<region>_plot.html` | gene order of the region in the reference and in drawn assemblies of both groups |
| `results/interpro_annotation.xlsx` | Pfam domains of the idiomorph genes per region and allele group |
| `go_analysis/all_candidate_genes.txt` | RefSeq genes of all kept regions, as input for GO enrichment |
| `statistics_data/` | depth histogram and per-gene depth tables |
| `temp/candidate_data_summary.json` | everything the `regions` step found: flank windows, allele groups, flank coordinates in each assembly |
| `logs/balsel_<time>.log` | log of every run |

Reasons in `dropped_candidate_regions.tsv`:

| reason | meaning |
|---|---|
| `at sequence end` | no flank gene on one side (region at the end of a contig or chromosome) |
| `flank depth` | mean flank depth below `min_depth_fraction` × N on both sides (with `depth_rule: both`: on at least one side) |
| `empty allele group` | no assembly with usable flanks in one of the two groups |
| `too few assemblies` | fewer than 0.3 × N assemblies with usable flanks |
| `small allele group` | one group has fewer than `min_group_fraction` × N assemblies |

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
| very many candidate regions | usually population structure or misassigned assemblies, see [method.md](method.md#5-known-limitations) |

## 6. Tests

```bash
PYTHONHASHSEED=0 pytest tests/unit tests/legacy   # about 15 s, no external tools needed
PYTHONHASHSEED=0 pytest tests/e2e                 # 2-4 min; needs minimap2, samtools, bedtools, AUGUSTUS, clinker
```

The end-to-end test runs a synthetic genome set through both `balsel` and the thesis code (`legacy/`) and
compares every output file. GitHub Actions runs both on every push and pull request
(`.github/workflows/tests.yml`).
