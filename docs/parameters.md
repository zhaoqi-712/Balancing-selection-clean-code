# Parameters

Every setting of `balsel`, grouped by the pipeline stage that uses it. Each group starts with what the
stage does, then explains each setting, how settings of the group work together, and what happens when
you raise or lower a value. The defaults are the settings of the thesis; the method itself is described in
[method.md](method.md).

A run config only lists what it changes; everything else comes from
[`src/balsel/default_config.yml`](../src/balsel/default_config.yml). Unknown keys are rejected.
`balsel check-config -c my.yml` prints the complete settings of a run.

Each table has an example value for every setting; letters in bold (**lo**, **k**, ...) are the symbols
used in the [method](method.md#2-notation) and the figures. Settings with a dot are nested in YAML. A run
config that changes a few settings of several groups looks like this:

```yaml
species: neurospora_crassa
reference_genome: GCF_000182925.2        # downloaded with its GFF3
augustus_species: neurospora_crassa
base_path: /scratch/me/balsel
assembly_list: data/accessions/neurospora_crassa.txt
seed: 7

annotation:
  id_label_ref: locus_tag
alignment:
  minimap2_preset: asm10                 # more divergent species
depth:
  lower_fraction: 0.3                    # lo
  upper_fraction: 0.7                    # hi
flanks:
  upstream_genes: 3                      # k
  downstream_genes: 3
  group_by: coverage
  group_min_coverage: 0.8                # c
extraction:
  assemblies_visualization: 5            # m
interpro:
  extra_args: [--goterms, -dp]           # no online lookup on compute nodes
  workers: 2
```

**Contents**

1. [Run and input files](#1-run-and-input-files): `species`, `base_path`, `reference_genome`, `reference_fasta`, `reference_gff`, `assembly_list`, `seed`
2. [Reference annotation](#2-reference-annotation): `augustus_species`, `annotation.*`, `augustus.*`
3. [Alignment](#3-alignment): `alignment.*`
4. [Depth and candidate genes](#4-depth-and-candidate-genes): `depth.*`, `candidates.*`
5. [Flanks and allele groups](#5-flanks-and-allele-groups): `flanks.*`
6. [Sequences and clinker plots](#6-sequences-and-clinker-plots): `extraction.*`, `clinker.*`
7. [Idiomorph genes and InterPro](#7-idiomorph-genes-and-interpro): `interpro.*`
8. [Thresholds in numbers](#8-thresholds-in-numbers): what the fractions mean for N = 11, 50, 100
9. [Which steps rerun after a change](#9-which-steps-rerun-after-a-change)

---

## 1. Run and input files

The pipeline compares N genome assemblies of one species with one reference genome. These settings say
which genomes, where the results go, and how the random draws are made.

| setting | default | meaning | example |
|---|---|---|---|
| `species` | required | name of the run; the output folder is `<base_path>/<species>/` and result files start with it | `neurospora_crassa` |
| `base_path` | required | folder for all outputs | `/scratch/me/balsel` |
| `reference_genome` | required | RefSeq accession of the reference (`GCF_...`), downloaded with its GFF3 annotation; with local files only a short name | `GCF_000002655.1`; with local files `af293_v2` |
| `reference_fasta` | none | local reference genome FASTA | `/data/ref/af293.fna` |
| `reference_gff` | none | local GFF3 annotation of `reference_fasta` | `/data/ref/af293.gff3` |
| `assembly_list` | `<base_path>/genome_accessions/<species>.txt` | text file with one NCBI assembly accession per line | `data/accessions/aspergillus_fumigatus_n50.txt` |
| `seed` | 42 | random seed for drawing assemblies for the clinker plots and InterPro | `7` |

**Reference: download or local files.** Give either a RefSeq accession in `reference_genome`, which is
downloaded with NCBI `datasets`, or both `reference_fasta` and `reference_gff`. With local files,
`reference_genome` is only a name used in file names (for example `af293_custom`). The run stops if only
one of the two files is given, or if the GFF names none of the FASTA's sequences. The GFF must be GFF3, and
its CDS features need the attributes named by `annotation.id_label_ref` and `annotation.protein_id_label`
(section 2).

**Assembly list.** You write this list. `balsel` does not choose assemblies, so the list file fully
defines the input genomes; its content (md5), not its path, is part of the resume fingerprint. N, the number of lines, scales every
depth and group threshold (section 8). Every line should be an assembly of the reference species: a
misassigned or duplicated assembly shifts all thresholds. `scripts/select_assemblies.py` can draft a list
from NCBI metadata (see the [user guide](user_guide.md#21-assembly-list)).

**Seed.** The thesis code drew assemblies without a seed, so plots and InterPro tables changed between
runs. With a fixed seed (and `PYTHONHASHSEED=0`, which `balsel` sets itself) the same assemblies are
drawn every time. Changing the seed changes which assemblies appear in the plots and the InterPro table,
not which regions are found.

---

## 2. Reference annotation

`balsel` uses two annotations of the reference. AUGUSTUS gene models (predicted by `balsel`) are the units
of the analysis: depth per gene, candidate genes and flank genes all use them. The reference GFF3 (RefSeq or
your own) gives the gene names and protein IDs in the result tables and the GO input list.

| setting | default | meaning | example |
|---|---|---|---|
| `augustus_species` | required | AUGUSTUS gene model (`augustus --species=help` lists them); used for the reference and for every extracted sequence | `aspergillus_fumigatus`, `neurospora_crassa` |
| `augustus.extra_args` | `[]` | extra AUGUSTUS options for every run, e.g. `[--genemodel=complete]` | `[--genemodel=complete]` |
| `augustus.parallel_reference_runs` | true | run the two reference predictions (GFF and GFF3 output) at the same time; no effect on results | `false` |
| `annotation.type_ref` | `mRNA` | feature type (3rd GFF column) that counts as a gene in the reference GFF | `transcript` (a non-NCBI GFF3) |
| `annotation.id_label_ref` | `locus_tag` | attribute that names a reference gene, e.g. `AFUA_1G00100` | `ID` or `Name` |
| `annotation.protein_id_label` | `protein_id` | attribute of the reference CDS features that holds the protein ID | `Name` |
| `annotation.type_augustus` | `transcript` | feature type that counts as a gene in the AUGUSTUS output | `transcript` |
| `annotation.key_words` | none | list of words that a GFF line must all contain to be kept, for both annotations | `[NC_007194.1]` (only lines of that chromosome) |

**How they fit together.** `type_ref`, `id_label_ref` and `protein_id_label` must match your GFF. The
defaults fit NCBI RefSeq annotations. For another annotation, look at its 3rd and 9th columns: for
example an Ensembl-style GFF3 might need `type_ref: mRNA`, `id_label_ref: gene_id` and
`protein_id_label: protein_id`. The run stops with a message listing the types in the file if
`type_ref` or `type_augustus` matches nothing, and stops if no feature carries `id_label_ref` or no CDS
carries both `id_label_ref` and `protein_id_label`.

**AUGUSTUS model.** Gene models from a related species work but give less exact gene boundaries (the
*C. parasitica* test used `magnaporthe_grisea`). `augustus.extra_args` passes options such as
`--genemodel=complete` (only complete genes) or `--UTR=on`; `--species` and `--gff3` are set by `balsel`.
Changing the model or its options changes every gene, so every later result changes.

**Key words.** With `key_words: [protein_coding]` only lines containing that word are kept, which removes
for example pseudogenes. Leave it empty unless you know the attribute exists in both annotations.

---

## 3. Alignment

Every assembly is aligned to the reference with minimap2, and all alignments go into one BAM file.
Secondary alignments are never written (`--secondary=no`), so each assembly adds at most one to the
depth at a base.

| setting | default | meaning | example |
|---|---|---|---|
| `alignment.minimap2_preset` | `asm5` | minimap2 preset: `asm5` accepts about 5 % sequence divergence, `asm10` about 10 %, `asm20` about 20 % | `asm10` |
| `alignment.minimap2_threads` | minimap2 default (3) | threads for minimap2; no effect on results | `8` |

**Preset.** This decides what "does not align" means, which is the signal the method looks for. With
`asm5` an allele that differs by more than about 5 % no longer aligns and lowers the depth. A looser preset
(`asm10`, `asm20`) aligns more divergent alleles, so fewer loci show intermediate depth; it suits species
with high diversity, where `asm5` would leave too little aligned. A stricter alignment cannot be chosen
with a preset.

---

## 4. Depth and candidate genes

For every reference base, the depth is the number of assemblies aligned there (`bedtools genomecov`). A
base with an intermediate depth, aligned in some assemblies but not in others, is the signal. Runs of such
bases are joined into stretches, and AUGUSTUS genes that overlap them are candidate genes. Neighbouring
candidate genes are merged into candidate regions.

| setting | default | meaning | example |
|---|---|---|---|
| `depth.lower_fraction` | 0.2 | lower end of the intermediate depth window, as a fraction of N (**lo**) | `0.3` |
| `depth.upper_fraction` | 0.8 | upper end of the window (**hi**) | `0.7` |
| `depth.merge_distance` | 2 | bases of intermediate depth at most this many bp apart are joined (`bedtools merge -d`) | `10` |
| `depth.min_region_length` | 200 | a joined stretch must be longer than this (bp) | `500` |
| `candidates.min_gene_length` | 300 | a candidate gene must be longer than this (bp) | `500` |
| `candidates.min_overlap` | 100 | at least this many bases of the gene lie in intermediate-depth stretches | `200` |
| `candidates.merge_rank_distance` | 2 | candidate genes at most this many positions apart in the gene order form one region | `1` |

**Depth window.** A base is in the window when 0.2 N ≤ depth ≤ 0.8 N, and a gene is a candidate when the
mean depth over its bases inside the stretches is strictly between 0.2 N and 0.8 N. The window is the
allele frequency the method can see: the reference allele must be carried by 20-80 % of the assemblies.
Narrowing it (for example 0.3-0.7) keeps loci where both alleles are common and drops rarer ones; widening
it finds rarer alleles but also more noise from single unusual assemblies. With small N the window is
coarse: at N = 11 it allows depths 3 to 8.

**Stretches.** `merge_distance` bridges small gaps (a base or two whose depth falls just outside the
window), and `min_region_length` removes short stretches caused by small indels or assembly gaps. Raising
`min_region_length` keeps only long divergent blocks.

**Candidate genes.** `min_overlap` says how much of a gene must be in the stretches; `min_gene_length`
removes short gene models. A gene can have a mean depth near N over its whole length and still be a
candidate, because only the bases inside the stretches count: a 240 bp divergent block in a long gene is
enough.

**Merging.** With `merge_rank_distance: 2`, candidate genes that are adjacent or separated by one other
gene form one region, because a locus can span several genes (the *A. fumigatus* mating-type locus has two).
Larger values make longer regions, which can hold several loci and which are harder to split into allele
groups (section 5). With 1 only adjacent candidate genes are merged.

---

## 5. Flanks and allele groups

For each candidate region, `balsel` checks that the genes around it are conserved, splits the assemblies
into a reference allele group and a divergent allele group, and keeps the region only if both groups are
large enough. Every region that fails is listed with the reason in
`results/dropped_candidate_regions.tsv`.

| setting | default | meaning | example |
|---|---|---|---|
| `flanks.upstream_genes` / `downstream_genes` | 5 / 5 | flank genes on each side of the region (**k**) | `3` / `3` |
| `flanks.min_depth_fraction` | 0.2 | mean depth of the flank genes must be at least this × N (**f**) | `0.3` |
| `flanks.depth_rule` | `either` | `either`: one side must reach it; `both`: both sides must | `both` |
| `flanks.group_by` | `region` | how the reference allele group is defined (below) | `coverage` |
| `flanks.group_min_coverage` | 0.9 | coverage needed with `group_by: coverage` (**c**) | `0.8` |
| `flanks.min_read_length_fraction` | 0.9 | an alignment over an interval must span at least this fraction of the interval's length on the assembly (**r**) | `0.8` |
| `flanks.max_interval_difference_pct` | 250 | the distance between an assembly's two anchor genes may differ from the reference distance by less than this (%) | `100` |
| `flanks.min_alignment_fraction` | 0.3 | at least this × N assemblies must have usable anchors on both sides (**a**) | `0.4` |
| `flanks.min_group_fraction` | 0.1 | each allele group must have at least this × N assemblies (**g**) | `0.05` |

The checks run in this order:

1. **Flank window.** The `upstream_genes` and `downstream_genes` AUGUSTUS genes next to the region. A
   region with no gene on one side (the end of a contig) is dropped (`at sequence end`). More flank genes
   give more chances to find an anchor in fragmented assemblies, but reach further from the locus.
2. **Flank depth.** The mean depth of the flank genes on a side, taken over the genes that exist, must be
   at least `min_depth_fraction` × N, on one side (`either`, the thesis code) or on both (`both`). This
   removes regions inside larger poorly aligned blocks, where the surroundings are not conserved.
   `both` is stricter and drops regions next to another divergent block; the thesis text can be read
   either way.
3. **Allele groups.** With `group_by: region` (the thesis code) an assembly is in the reference group when
   one single alignment covers the whole region and spans at least `min_read_length_fraction` of it.
   With `group_by: coverage` the assembly's alignments together must cover at least
   `group_min_coverage` of the region, so an alignment split by an indel, a contig break or a small
   rearrangement still counts. All other assemblies form the divergent group. `region` undercounts the
   reference group in long regions (tens of kb, several genes), where few assemblies have one unbroken
   alignment; `coverage` corrects that but changes results, so it is off by default. `coverage` has its
   own blind spot: coverage is measured over the whole region, so when the divergent part is a short
   insertion or deletion (under 1 − c of the region), assemblies without it still reach c and count as
   reference. On 50 and 100 *A. fumigatus* genomes it gained 2-3 long regions and lost 6-8 regions of
   this kind; the known loci were kept under both rules
   ([comparison](phase4_scaling/README.md#grouping-rule-region-against-coverage-phase-5)).

   <img src="img/grouping.svg" width="820" alt="Three assemblies under the two grouping rules: A, one alignment over the whole region, is in the reference group under both; B, two alignment pieces covering 96 %, is divergent under region and reference under coverage; C, not aligned in the region, is divergent under both.">

4. **Anchors.** For each assembly, the outermost flank gene on each side that one of its alignments fully
   covers (and spans ≥ `min_read_length_fraction`) is its anchor. Both anchors must be on the same contig,
   and the anchor-to-anchor distance must differ from the reference by less than
   `max_interval_difference_pct`. These anchors give the coordinates used to extract the region from the
   assembly in section 6. Assemblies without usable anchors are not counted in either group. A smaller
   `max_interval_difference_pct` excludes assemblies with large insertions or deletions between the
   anchors.
5. **Group sizes.** Both groups must have at least one assembly (`empty allele group`), together at least
   `min_alignment_fraction` × N (`too few assemblies`), and each at least `min_group_fraction` × N
   (`small allele group`). Raising `min_group_fraction` keeps only loci where both alleles are common;
   lowering it keeps loci with a rare allele, as long as the rare allele is still carried by enough
   assemblies to be more than noise. In the thesis code the group minimum was `min_alignment_fraction` / 3;
   the default 0.1 gives the same result for every N.

---

## 6. Sequences and clinker plots

For each kept region, the sequence between the two anchors (plus a margin) is extracted from a random
sample of assemblies of each group and from the reference, annotated with AUGUSTUS and drawn with clinker,
which links similar genes between the sequences.

| setting | default | meaning | example |
|---|---|---|---|
| `extraction.extend` | 5000 | bp added on both sides of the anchor-to-anchor sequence (**e**) | `10000` |
| `extraction.assemblies_visualization` | 7 | assemblies drawn per allele group for the plots (**m**) | `5` |
| `extraction.assemblies_interpro` | 15 | assemblies per allele group in total for InterPro: the m above plus up to s − m more (**s**) | `20` |
| `clinker.identity_visualization` | 0.3 | clinker `-i` for the plots: gene pairs below this protein identity are not linked | `0.5` |
| `clinker.identity_data` | 0.01 | clinker `-i` for the comparison tables used in section 7 | `0.05` |

**Sample sizes.** More assemblies per group give a fuller picture but larger, slower plots; the run time
of these steps grows with the number of kept regions × the sample size, not with N. When a group has fewer
assemblies than the sample size, all of them are used. `assemblies_interpro` must be at least
`assemblies_visualization`.

**Margin.** `extend` shows the context around the anchors in the plots. A larger margin helps to see
whether the locus sits in a larger rearranged block, and adds a little AUGUSTUS time.

**clinker identity.** `identity_visualization` only changes which links are drawn: 0.3 shows clearly
related genes. `identity_data` is kept very low so that the tables contain almost every gene pair, and the
thresholds of section 7 do the selection.

---

## 7. Idiomorph genes and InterPro

The idiomorph is the part of the region that differs between the groups. For each region `balsel` finds
the nearest conserved gene on each side (the conserved anchors), takes the genes between them in every
sampled assembly as idiomorph genes, and annotates their proteins with InterProScan.

| setting | default | meaning | example |
|---|---|---|---|
| `interpro.enabled` | true | run steps 9-11 (more sequences, clinker tables, InterPro); with `false` the run ends after the clinker plots | `false` |
| `interpro.high_threshold` | 0.85 | protein identity at which a flank gene counts as conserved in an assembly | `0.9` |
| `interpro.ratio_threshold` | 0.6 | fraction of the assemblies of each group in which the gene must be conserved | `0.5` |
| `interpro.max_reference_gene_tries` | 4 | genes tried on each side, moving outwards, before giving up | `6` |
| `interpro.basic_threshold` | 0.4 | minimum identity for finding the anchor's matching gene in each assembly | `0.3` |
| `interpro.applications` | `[Pfam]` | InterProScan member databases | `[Pfam, SMART]` |
| `interpro.extra_args` | `[--goterms]` | extra InterProScan options, e.g. `[--goterms, -dp]` | `[--goterms, -dp]` |
| `interpro.workers` | 4 | InterProScan runs at the same time, each needs up to about 15 GB; no effect on results | `2` |

**Finding the conserved anchors.** Starting with the reference gene next to the region and moving
outwards, `balsel` takes the first gene whose best clinker match has identity ≥ `high_threshold` in at
least `ratio_threshold` of the reference-group assemblies and of the divergent-group assemblies. It tries
up to `max_reference_gene_tries` genes per side; if none qualifies, the region gets no InterPro rows. A
lower `high_threshold` or `ratio_threshold` finds anchors closer to the locus (fewer genes counted as
idiomorph); higher values push the anchors outwards and include more genes.

**Matching in each assembly.** Once an anchor is chosen, its best match with identity ≥ `basic_threshold`
marks the boundary in each assembly. Assemblies without such a match on both sides are left out of the
InterPro table for that region.

**InterProScan.** `applications` chooses the databases (for example `[Pfam, PANTHER]`); more databases
take longer. `extra_args` is added to the command; `-f tsv -t p -i -appl -b` are set by `balsel`. Use
`-dp` when the compute nodes cannot reach the EBI lookup service: InterProScan then computes everything
locally without trying the service first.

---

## 8. Thresholds in numbers

The fractions are multiplied by N, the number of lines in the assembly list.

| threshold | setting | N = 11 | N = 50 | N = 100 |
|---|---|---:|---:|---:|
| intermediate depth, bases | `depth.lower_fraction` – `upper_fraction` | 2.2 – 8.8 | 10 – 40 | 20 – 80 |
| mean flank depth | `flanks.min_depth_fraction` | ≥ 2.2 | ≥ 10 | ≥ 20 |
| assemblies with anchors | `flanks.min_alignment_fraction` | ≥ 3.3 | ≥ 15 | ≥ 30 |
| assemblies per allele group | `flanks.min_group_fraction` | ≥ 1.1 | ≥ 5 | ≥ 10 |

At N = 11 one group of 2 assemblies is enough, so results from small sets are noisy; the thesis found
75-80 % sensitivity with about 30 genomes and 80-90 % with more than 100.

---

## 9. Which steps rerun after a change

Each finished step stores a fingerprint of the settings it uses. When a setting changes, the first step
that uses it reruns, and so do all steps after it.

| changed setting | first step that reruns |
|---|---|
| `species`, `reference_genome`, `reference_fasta`, `reference_gff`, `assembly_list` (content) | `download` (everything) |
| `alignment.minimap2_preset` | `align` |
| `augustus_species`, `annotation.*`, `augustus.extra_args` | `annotate_reference` |
| `depth.*` | `depth` |
| `candidates.*`, `flanks.*` | `regions` |
| `seed`, `extraction.*` | `sequences` |
| `clinker.identity_visualization` | `clinker_plots` |
| `clinker.identity_data` | `clinker_data` |
| `interpro.*` except `workers` | `interpro` |
| `alignment.minimap2_threads`, `interpro.workers`, `augustus.parallel_reference_runs` | nothing (no effect on results) |

`base_path` is where the run lives: a new `base_path` starts a new run. The fingerprint covers settings,
not code: after changing the code, rerun from the first affected step with `--from-step`.
