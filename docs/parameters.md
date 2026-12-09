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
augustus:
  workers: 8                             # = CPUs of the job
```

**Contents**

1. [Run and input files](#1-run-and-input-files): `species`, `base_path`, `reference_source`, `reference_genome`, `reference_fasta`, `reference_gff`, `assembly_source`, `assembly_list`, `assembly_folder`, `seed`
2. [Reference annotation](#2-reference-annotation): `augustus_species`, `annotation.*`, `augustus.*`
3. [Alignment](#3-alignment): `alignment.*`
4. [Depth and candidate genes](#4-depth-and-candidate-genes): `depth.*`, `candidates.*`
5. [Flanks and allele groups](#5-flanks-and-allele-groups): `flanks.*`
6. [Sequences and clinker plots](#6-sequences-and-clinker-plots): `extraction.*`, `clinker.*`, `assembly_annotation.*`
7. [Idiomorph genes and InterPro](#7-idiomorph-genes-and-interpro): `interpro.*`
8. [Thresholds in numbers](#8-thresholds-in-numbers): what the fractions mean for N = 11, 50, 100
9. [Which steps rerun after a change](#9-which-steps-rerun-after-a-change)

---

## 1. Run and input files

The pipeline compares *N* genome assemblies of one species with one reference genome. These settings say
where the results go, where the reference and the assemblies come from, and how the random draws are made.

Both inputs can come from NCBI (downloaded by accession) or from files you already have. Two switches say
which: `reference_source` for the reference and `assembly_source` for the assemblies. Each switch decides
which of the settings below are used; giving a setting that belongs to the other source stops the run
with a message that names the switch to change.

| setting | used when | default | what it does | example |
|---|---|---|---|---|
| `species` | always (required) | – | name of the run; the output folder is `<base_path>/<species>/` and result files start with it | `neurospora_crassa` |
| `base_path` | always (required) | – | folder for all outputs | `/scratch/me/balsel` |
| `reference_source` | always | `ncbi` | where the reference comes from: `ncbi` downloads `reference_genome`; `local` copies `reference_fasta` and `reference_gff` | `local` |
| `reference_genome` | `reference_source: ncbi` (required) | – | RefSeq accession (`GCF_...`) of the reference; its genome and GFF3 annotation are downloaded with NCBI `datasets` | `GCF_000002655.1` |
| | `reference_source: local` (optional) | `local_reference` | only a short name for the reference, used in file names | `af293_v2` |
| `reference_fasta` | `reference_source: local` (required) | – | path to the reference genome FASTA | `/data/ref/af293.fna` |
| `reference_gff` | `reference_source: local` (required) | – | path to the GFF3 annotation of `reference_fasta` | `/data/ref/af293.gff3` |
| `assembly_source` | always | `ncbi` | where the assemblies come from: `ncbi` downloads the accessions in `assembly_list`; `local` uses the FASTA files in `assembly_folder` | `local` |
| `assembly_list` | `assembly_source: ncbi` | `<base_path>/genome_accessions/<species>.txt` | path to a text file with one NCBI assembly accession per line; each is downloaded | `data/accessions/aspergillus_fumigatus_n50.txt` |
| `assembly_folder` | `assembly_source: local` (required) | – | path to a folder with one FASTA file per assembly | `/data/strains/` |
| `seed` | always | 42 | random seed for drawing assemblies for the clinker plots and InterPro | `7` |

**The four combinations.** Each source is chosen on its own:

```yaml
# (a) both from NCBI (the default): accession + accession list
reference_genome: GCF_000002655.1
assembly_list: data/accessions/aspergillus_fumigatus_n50.txt

# (b) both local: paths only, no accession
reference_source: local
reference_fasta: /data/ref/af293.fna
reference_gff: /data/ref/af293.gff3
assembly_source: local
assembly_folder: /data/strains/

# (c) local reference, assemblies from NCBI; (d), the other way round, is built the same way
reference_source: local
reference_fasta: /data/ref/af293.fna
reference_gff: /data/ref/af293.gff3
assembly_list: data/accessions/aspergillus_fumigatus_n50.txt
```

**Reference from NCBI** (`reference_source: ncbi`). `reference_genome` must be a RefSeq assembly that has
a GFF3 annotation; `reference_fasta` and `reference_gff` must not be given.

**Reference from local files** (`reference_source: local`). Give both paths. The files are copied into the
run folder under the names a download would get, so the later steps do not see a difference. The run stops
if the GFF names none of the FASTA's sequences (for example `chr1` against `NC_007194.1`). The GFF must be
GFF3, and its CDS features need the attributes named by `annotation.id_label_ref` and
`annotation.protein_id_label` (section 2); a non-NCBI GFF3 usually needs those settings changed.

**Assemblies from NCBI** (`assembly_source: ncbi`). You write the accession list; `balsel` does not choose
assemblies, so the list fully defines the input genomes. Its content (md5), not its path, is part of the
resume fingerprint. `scripts/select_assemblies.py` can draft a list from NCBI metadata (see the
[user guide](user_guide.md#21-assemblies)).

**Assemblies from a local folder** (`assembly_source: local`). Every file in `assembly_folder` ending in
`.fna`, `.fa`, `.fasta` or `.fas` (optionally `.gz`) is one assembly; other files are ignored. `assembly_list`
must not be given. The files get IDs `LOC_000001.1`, `LOC_000002.1`, ... in name order, because the
pipeline reads the assembly from the first part of every contig name. These IDs appear in all result
tables and plots; `<base_path>/<species>/genome_accessions/local_assemblies.tsv` lists which file each ID
is. Adding or removing a file renumbers the files after it and reruns the pipeline from `download`. The
renaming can change where minimap2 places reads with several equally good hits (MAPQ 0), so depth near the
thresholds may differ slightly from a run on the same assemblies downloaded from NCBI
([example](species_test/README.md#rerun-with-the-phase-6-version)).

**N.** In both cases *N*, the number of assemblies, scales every depth and group threshold (section 8).
Every assembly should be of the reference species: a misassigned or duplicated assembly shifts all
thresholds.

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
| `augustus.workers` | 1 | AUGUSTUS runs at the same time on the extracted sequences (steps 7. `sequences` and 9. `interpro_sequences`, one run per sequence file); set it to the number of CPUs of the job to make these steps faster; no effect on results | `8` |
| `annotation.type_ref` | `mRNA` | feature type (3rd GFF column) that counts as a gene in the reference GFF | `transcript` (a non-NCBI GFF3) |
| `annotation.id_label_ref` | `locus_tag` | attribute that names a reference gene, e.g. `AFUA_1G00100` | `ID` or `Name` |
| `annotation.protein_id_label` | `protein_id` | attribute of the reference CDS features that holds the protein ID | `Name` |
| `annotation.type_augustus` | `transcript` | feature type that counts as a gene in the AUGUSTUS output | `transcript` |
| `annotation.key_words` | none | *Optional.* list of words that a GFF line must all contain to be kept, for both annotations | `[NC_007194.1]` (only lines of that chromosome) |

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

**Preset.** This decides what "does not align" means, which is the signal the method looks for. With the
default preset `asm5`, an allele that differs by more than about 5 % no longer aligns and lowers the depth. A looser preset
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

**Depth window.** A base is in the window when *lo*·*N* ≤ depth ≤ *hi*·*N* (*lo* = `lower_fraction`,
default 0.2; *hi* = `upper_fraction`, default 0.8), and a gene is a candidate when the mean depth over its
bases inside the stretches is strictly between *lo*·*N* and *hi*·*N*. The window is the allele frequency
the method can see: the reference allele must be carried by a fraction *lo* to *hi* of the assemblies
(default 20-80 %). Narrowing it (for example *lo* = 0.3, *hi* = 0.7) keeps loci where both alleles are
common and drops rarer ones; widening it finds rarer alleles but also more noise from single unusual
assemblies. With small *N* the window is coarse: with the defaults at *N* = 11 it allows depths 3 to 8.

**Stretches.** `merge_distance` (default 2 bp) bridges small gaps, a base or two whose depth falls just
outside the window, and `min_region_length` (default 200 bp) removes short stretches caused by small
indels or assembly gaps. Raising
`min_region_length` keeps only long divergent blocks.

**Candidate genes.** `min_overlap` (default 100 bp) says how much of a gene must be in the stretches;
`min_gene_length` (default 300 bp) removes short gene models. A gene can have a mean depth near *N* over
its whole length and still be a candidate, because only the bases inside the stretches count: a divergent
block just longer than `min_overlap` in a long gene is enough.

**Merging.** With `merge_rank_distance` = 2 (the default), candidate genes that are adjacent or
separated by one other gene form one region, because a locus can span several genes (the *A. fumigatus* mating-type locus has two).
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
| `flanks.group_min_coverage` | 0.9 | *Only with `group_by: coverage`.* coverage needed with `group_by: coverage` (**c**) | `0.8` |
| `flanks.min_read_length_fraction` | 0.9 | an alignment over an interval must span at least this fraction of the interval's length on the assembly (**r**) | `0.8` |
| `flanks.max_interval_difference_pct` | 250 | the distance between an assembly's two anchor genes may differ from the reference distance by less than this (%) | `100` |
| `flanks.min_alignment_fraction` | 0.3 | at least this × N assemblies must have usable anchors on both sides (**a**) | `0.4` |
| `flanks.min_group_fraction` | 0.1 | each allele group must have at least this × N assemblies (**g**) | `0.05` |

The checks run in this order:

1. **Flank window.** The *k* AUGUSTUS genes on each side of the region (`upstream_genes`,
   `downstream_genes`, default 5 each). A
   region with no gene on one side (the end of a contig) is dropped (`at sequence end`). More flank genes
   give more chances to find an anchor in fragmented assemblies, but reach further from the locus.
2. **Flank depth.** The mean depth of the flank genes on a side, taken over the genes that exist, must be
   at least *f*·*N* (*f* = `min_depth_fraction`, default 0.2), on one side (`depth_rule: either`, the
   default and the thesis code) or on both (`both`). This
   removes regions inside larger poorly aligned blocks, where the surroundings are not conserved.
   `both` is stricter and drops regions next to another divergent block; the thesis text can be read
   either way.
3. **Allele groups.** With `group_by: region` (the thesis code) an assembly is in the reference group when
   one single alignment covers the whole region and spans at least a fraction *r* of it
   (`min_read_length_fraction`, default 0.9). With `group_by: coverage` the assembly's alignments together
   must cover at least a fraction *c* of the region (`group_min_coverage`, default 0.9), so an alignment split by an indel, a contig break or a small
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
   covers (and spans at least the fraction *r*) is its anchor. Both anchors must be on the same contig,
   and the anchor-to-anchor distance must differ from the reference by less than
   `max_interval_difference_pct` (default 250 %). These anchors give the coordinates used to extract the region from the
   assembly in section 6. Assemblies without usable anchors are not counted in either group. A smaller
   `max_interval_difference_pct` excludes assemblies with large insertions or deletions between the
   anchors.
5. **Group sizes.** Both groups must have at least one assembly (`empty allele group`), together at least
   *a*·*N* (*a* = `min_alignment_fraction`, default 0.3; `too few assemblies`), and each at least *g*·*N*
   (*g* = `min_group_fraction`, default 0.1; `small allele group`). Raising `min_group_fraction` keeps only loci where both alleles are common;
   lowering it keeps loci with a rare allele, as long as the rare allele is still carried by enough
   assemblies to be more than noise. In the thesis code the group minimum was *a* / 3; the default
   *g* = 0.1 gives the same result for every *N*.

---

## 6. Sequences and clinker plots

For each kept region, the sequence between the two anchors (plus a margin) is extracted from a random
sample of assemblies of each group and from the reference, annotated with AUGUSTUS and drawn with clinker,
which links similar genes between the sequences.

| setting | default | meaning | example |
|---|---|---|---|
| `extraction.extend` | 5000 | bp added on both sides of the anchor-to-anchor sequence (**e**) | `10000` |
| `extraction.assemblies_visualization` | 7 | assemblies drawn per allele group for the plots (**m**) | `5` |
| `extraction.assemblies_interpro` | 15 | *Only with `interpro.enabled: true`.* assemblies per allele group in total for InterPro: the m above plus up to s − m more (**s**) | `20` |
| `clinker.identity_visualization` | 0.3 | clinker `-i` for the plots: gene pairs below this protein identity are not linked | `0.5` |
| `clinker.identity_data` | 0.01 | *Only with `interpro.enabled: true`.* clinker `-i` for the comparison tables used in section 7 | `0.05` |

**Sample sizes.** *m* (`assemblies_visualization`, default 7) assemblies per group are drawn for the plots
and *s* (`assemblies_interpro`, default 15) for InterPro. More assemblies per group give a fuller picture but larger, slower plots; the run time
of these steps grows with the number of kept regions × the sample size, not with N. When a group has fewer
assemblies than the sample size, all of them are used. `assemblies_interpro` must be at least
`assemblies_visualization`.

**Margin.** `extend` (*e*, default 5000 bp) shows the context around the anchors in the plots. A larger margin helps to see
whether the locus sits in a larger rearranged block, and adds a little AUGUSTUS time.

**clinker identity.** `identity_visualization` only changes which links are drawn: the default 0.3 shows
clearly related genes. `identity_data` (default 0.01) is kept very low so that the tables contain almost every gene pair, and the
thresholds of section 7 do the selection.

### 6.1 Assemblies with their own annotation (`assembly_annotation`)

By default every extracted assembly region is annotated with AUGUSTUS. When some assemblies already have a
gene annotation (NCBI, funannotate, BRAKER, a lab annotation), switch `assembly_annotation.enabled` on and
say where the files are. Those assemblies then show their own genes in the clinker plots and give their own
proteins to InterPro; assemblies without an annotation still get AUGUSTUS. Steps 1 to 6 (alignment, depth,
regions) never use assembly annotations, so the candidate regions and allele groups do not change.

| setting | default | meaning | example |
|---|---|---|---|
| `assembly_annotation.enabled` | `false` | use the assemblies' own annotations | `true` |
| `assembly_annotation.table` | – | optional table, tab- or comma-separated, `assembly` and `annotation file` per line (a header row and `#` lines are skipped) | `data/annotations.tsv` |
| `assembly_annotation.folder` | – | folder of the annotation files; relative paths in the table are relative to it. Without a table, files are matched by name | `/data/annotations/` |
| `assembly_annotation.translation_table` | 1 | NCBI genetic code used to translate the CDS for InterPro | `1` |

`enabled: true` needs `table`, `folder` or both. Annotation files are GFF3 or GTF, plain or `.gz`; only the
CDS lines and their parents (mRNA/transcript, gene) are used, and a `##FASTA` section is ignored.

**Naming the assembly.** In the table, the first column is the assembly accession (`GCA_000150145.1`). For
local assemblies (`assembly_source: local`) it can be the FASTA file name (`strain_A.fasta.gz`), the file
name without extension (`strain_A`) or the run ID (`LOC_000001.1`). Without a table, a file of `folder`
belongs to an assembly when its name starts with the accession, or with the local FASTA file name without
extension, followed by a non-alphanumeric character or the end: `GCA_000150145.1_ASM15014v1_genomic.gff.gz`
or `strain_A.gff3`. Two files for one assembly stop the run; use a table then.

```tsv
assembly	annotation
GCA_000150145.1	A1163/genomic.gff.gz
strain_A.fasta.gz	/lab/annotations/strain_A.funannotate.gff3
```

**How the annotation is integrated.** For each extracted region the genes whose coding sequence lies fully
inside the region are moved to region coordinates (mirrored when the region is reverse-complemented) and
written in the same shape as AUGUSTUS output: one transcript per gene (the one with the longest CDS),
`gene`/`mRNA`/`CDS` lines named `<label>`, `<label>.t1`, `<label>.t1.cds`, and the translated protein in a
`# protein sequence = [...]` comment. clinker and the InterPro step therefore read them exactly like
AUGUSTUS genes. `<label>` is the gene's locus_tag (or its ID or Name, without NCBI's `gene-` prefix), with
`.`, spaces and similar separators replaced by `_`; the original ID and product are kept as the
`original_id` and `product` attributes. A region in which the annotation has no complete gene (for example
because the contig is not annotated) falls back to AUGUSTUS.

`extract_sequences/clinker_visualization/annotation_sources.tsv` (and the same file in `clinker_interpro/`)
lists for every extracted region and assembly whether its genes came from the assembly's annotation or from
AUGUSTUS. The run stops early when a table row names an unknown assembly or a missing file, or when an
annotation names none of its assembly's contigs (for example `chr1` against `CP0123.1`).

**Things to keep in mind.** Gene models from different sources split and merge genes differently, so
a plot that mixes annotated and AUGUSTUS assemblies can show differences that come from the annotation,
not from the genome; the reference region is always drawn with both its AUGUSTUS and its RefSeq annotation
for comparison. Annotations are parsed once into `assembly_annotations/` in the run folder.

---

## 7. Idiomorph genes and InterPro

The idiomorph is the part of the region that differs between the groups. For each region `balsel` finds
the nearest conserved gene on each side (the conserved anchors), takes the genes between them in every
sampled assembly as idiomorph genes, and annotates their proteins with InterProScan.
All settings of this section except `enabled` are used only with `interpro.enabled: true` (the default).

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
outwards, `balsel` takes the first gene whose best clinker match has identity ≥ `high_threshold`
(default 0.85) in at least a fraction `ratio_threshold` (default 0.6) of the reference-group assemblies and
of the divergent-group assemblies. It tries up to `max_reference_gene_tries` (default 4) genes per side; if none qualifies, the region gets no InterPro rows. A
lower `high_threshold` or `ratio_threshold` finds anchors closer to the locus (fewer genes counted as
idiomorph); higher values push the anchors outwards and include more genes.

**Matching in each assembly.** Once an anchor is chosen, its best match with identity ≥ `basic_threshold`
(`basic_threshold`, default 0.4) marks the boundary in each assembly. Assemblies without such a match on both sides are left out of the
InterPro table for that region.

**InterProScan.** `applications` chooses the databases (for example `[Pfam, PANTHER]`); more databases
take longer. `extra_args` is added to the command; `-f tsv -t p -i -appl -b` are set by `balsel`. Use
`-dp` when the compute nodes cannot reach the EBI lookup service: InterProScan then computes everything
locally without trying the service first.

---

## 8. Thresholds in numbers

The fractions are multiplied by *N*, the number of assemblies. The table shows the default fractions;
with other settings, multiply your values by *N* in the same way.

| threshold | setting | N = 11 | N = 50 | N = 100 |
|---|---|---:|---:|---:|
| intermediate depth, bases (*lo*·*N* – *hi*·*N*) | `depth.lower_fraction` – `upper_fraction`, default 0.2 – 0.8 | 2.2 – 8.8 | 10 – 40 | 20 – 80 |
| mean flank depth (*f*·*N*) | `flanks.min_depth_fraction`, default 0.2 | ≥ 2.2 | ≥ 10 | ≥ 20 |
| assemblies with anchors (*a*·*N*) | `flanks.min_alignment_fraction`, default 0.3 | ≥ 3.3 | ≥ 15 | ≥ 30 |
| assemblies per allele group (*g*·*N*) | `flanks.min_group_fraction`, default 0.1 | ≥ 1.1 | ≥ 5 | ≥ 10 |

With the defaults at *N* = 11 one group of 2 assemblies is enough, so results from small sets are noisy; the thesis found
75-80 % sensitivity with about 30 genomes and 80-90 % with more than 100.

---

## 8a. Insertions

`insertions.enabled` (default false) adds the insertion analysis ([method, 4a](method.md#4a-insertions-relative-to-the-reference-optional));
its results go to `<base_path>/<species>/insertions/`. It uses the depth window (`depth.lower_fraction`,
`depth.upper_fraction`) on the number of reference assemblies at a site, and all `flanks.*`, `extraction.*`,
`clinker.*` and `interpro.*` settings as the depth analysis does. Turning it on in a finished run adds the
insertion steps; the depth steps are not redone.

| setting | default | meaning |
|---|---|---|
| `insertions.min_length` | 200 | an insertion counts when it adds at least this many bp to an assembly. Lower values pick up small indels and short transposon fragments. |
| `insertions.breakpoint_window` | 50 | breakpoints of different assemblies within this distance are one site; also the largest reference gap or overlap between two alignments of one contig at an insertion, and how far past the site a reference assembly's alignment must reach. |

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
| `seed`, `extraction.*`, `assembly_annotation.*` (the matched files by name and size) | `sequences` |
| `clinker.identity_visualization` | `clinker_plots` |
| `clinker.identity_data` | `clinker_data` |
| `interpro.*` except `workers` | `interpro` |
| `insertions.min_length`, `insertions.breakpoint_window` | `insertion_sites` |
| `alignment.minimap2_threads`, `interpro.workers`, `augustus.parallel_reference_runs`, `augustus.workers` | nothing (no effect on results) |

`base_path` is where the run lives: a new `base_path` starts a new run. The fingerprint covers settings,
not code: after changing the code, rerun from the first affected step with `--from-step`.
