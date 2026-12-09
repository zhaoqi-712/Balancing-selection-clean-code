# 3. Pipeline logic

For each step: what it does → external tools and parameters → thresholds (with code location) → biological meaning → implementation details worth knowing.
Line numbers refer to files in `extract_allele/Scripts/input_merged_region/` of the original repository (commit `f7ffb5a`). Page numbers refer to `Thesis_Zhaoqi.pdf`.

**Evidence tags** (used in all phase 1 documents):
- **[code]** read directly from the code; **[verified]** confirmed by running a minimal example;
- **[thesis pN]** text on page N of the thesis; **[docs]** official documentation of an external tool, or a statement by its author (with link);
- **[guess]** my inference, followed by how to verify it. Phase 2 checks these one by one on a real run.

**Decision (Zhaoqi Leng, checkpoint 1):** where the thesis and the code disagree, the code is authoritative. The values below are the code values. The 20–80% depth window is correct but must become configurable (phase 3).

## 3.0 All thresholds at a glance

| Parameter | Value | Location | Purpose |
|---|---|---|---|
| `lower_limit` | `0.2 × N` | `run_analysis.py:112` | Lower bound of intermediate depth (matches thesis p10); also used as the lower bound of the mean depth of flanking genes (thesis p10-11; for the meaning of "or" see 07 #12) |
| `upper_limit` | `0.8 × N` | `run_analysis.py:113` | Upper bound of intermediate depth |
| `base_interval` | `"2"` | `run_analysis.py:125` | `bedtools merge -d 2`: bases ≤2 bp apart are merged |
| `min_length_region` | 200 | `run_analysis.py:124` | Merged intermediate-depth regions must be >200 long (the code actually computes `end-start-1`, see the issue list) |
| `min_length_gene` | 300 | `run_analysis.py:121` | Candidate transcripts must be >300 bp |
| `min_overlap` | 100 | `run_analysis.py:126` | Transcript must overlap intermediate-depth regions by ≥100 bp |
| Merge distance | rank difference ≤2 | `merge_region.py:204` | Candidate genes that are adjacent or separated by one gene are merged into one region |
| `up_num` / `down_num` | 5 / 5 | `run_analysis.py:106-107` | 5 AUGUSTUS genes on each side are anchor candidates |
| Full coverage | the alignment must span the whole interval | `analyze_position.py:58-60` | Decides whether an assembly "carries" a reference segment |
| Deletion tolerance | aligned length ≥ 0.9 × reference length | `analyze_position.py:86` | An interval with >10% deleted does not count as covered |
| Interval difference | `< 250 %` | `analyze_position.py:587,606,609` | The anchor-to-anchor distance in an assembly may differ from the reference distance by less than 250% |
| `minimal_alignment` | `0.3 × N` | `run_analysis.py:117` | Minimum total number of assemblies with valid anchors (both groups) |
| Per-group minimum | `minimal_alignment / 3 = 0.1 × N` | `analyze_position.py:695` | The ref group and the diver group each need at least this many assemblies |
| `assembly_num` | 7 | `run_analysis.py:108` | 7 random assemblies per group are drawn for the clinker plot |
| `assembly_num_interpro` | 15 | `run_analysis.py:109` | At most 15 assemblies per group for the InterPro analysis |
| `extend` | 5000 | `run_analysis.py:120` | 5 kb added on each side when extracting sequences |
| `identity_visualization` | 0.3 | `run_analysis.py:128` | Minimum protein identity shown in clinker plots |
| clinker data threshold | 0.01 | `run_analysis.py:283` | Almost no filtering when exporting the alignment table |
| `high_threshold` | 0.85 | `run_analysis.py:267` | Identity that defines a "conserved anchor gene". **Thesis p11 says >80%** |
| `basic_threshold` | 0.4 | `run_analysis.py:268` | Identity that defines a "homologous gene". **Thesis p12 says 30%** |
| `ratio_threhold` | 0.6 | `run_analysis.py:271` | The anchor gene must be highly conserved in ≥60% of the ref group and ≥60% of the diver group. **Thesis p11 says >80%** |
| `low_threshold` | 0.6 | `run_analysis.py:269` | **Unused** |
| `transfer_id` | True | `run_analysis.py:122` | **Unused** |
| Anchor search attempts | at most 4 genes | `load_clinker_csv.py:185` | At most 4 genes outward from the candidate region are tried as conserved anchors |
| Hard-coded interval | `interval_difference=250` | `analyze_position.py:587` | Not in `run_analysis.py`, so it cannot be changed from outside |

Example with N = 10: intermediate depth = 2–8 assemblies; total assemblies with valid anchors ≥ 3; each group ≥ 1.

---

## 3.1 Preparation: download, rename, align (`prepare_alignment.py`)

**What it does**

1. `download_genomes()` (`:14`): for each line of `genome_accessions/{species}.txt` it runs
   `datasets download genome accession {acc} --filename {acc}.zip`, unzips `*genomic.fna` and saves it as `{acc}_{original file name}`.
2. `modify_name_path()` (`:109`): renames the sequences of **every** `.fna` in `assembly_dir` to `{file name without genomic.fna}{original sequence name}`, i.e.
   `GCA_X.1_GCA_X.1_ASMxxx_CM000169.1`. Later `analyze_position.py:65-67` uses `split("_")` and takes the first two fields as the accession and the last field as the contig name.
3. `download_reference_genome()` (`:120`): `datasets download genome accession REF --include genome,gff3`.
4. `align_assemblies_to_reference()` (`:235`):
   ```
   minimap2 -ax asm5 --secondary=no REF.fna asm1.fna asm2.fna ... | samtools view -bS - | samtools sort -o X.sorted.bam
   samtools index X.sorted.bam
   ```
   - `-x asm5`: preset for assembly-to-reference alignment. [thesis p9] "allows 5% sequence divergence".
   - `--secondary=no`: no secondary alignments, but supplementary alignments (one contig aligned in pieces to several places) are still written [code + minimap2 default behaviour]. [docs] `bedtools genomecov` counts both secondary and supplementary alignments towards depth ([Biostars 220499](https://www.biostars.org/p/220499)). So one assembly can contribute depth >1 at repeats. **[guess] Small effect for A. fumigatus**; to verify: in phase 2 count supplementary records with `samtools view -c -f 2048` and compare `samtools depth` with and without `-G 2304`.
   - [code] There is no `-t`, so minimap2 uses its default thread count; all assemblies are passed as queries in one call.

**Biological meaning** [thesis p9, Fig 1A-B]: only genomes that carry the same idiomorph as the reference align at that locus; genomes with a divergent idiomorph do not. A balancing-selection locus therefore shows intermediate relative depth. Most conserved regions have high depth; loci where the reference carries a rare idiomorph have low depth; neither is a target.

## 3.2 Re-annotating the reference (AUGUSTUS)

`prepare_augustus_reference()` (`prepare_alignment.py:304`) calls `run_augustus_on_fasta()` (`make_outputs.py:98`) twice:

```
augustus --species={augustus_species} --gff3=off REF_genomic.fna > REF_genomic_AUGUSTUS.gff
augustus --species={augustus_species} --gff3=on  REF_genomic.fna > REF_genomic_AUGUSTUS.gff3
```
Both are skipped if the output already exists. `extract_annotations()` then keeps only rows whose 3rd column is `transcript` (`--type_annotation_augustus`); for the RefSeq annotation it keeps only `mRNA`.

**Why AUGUSTUS instead of the RefSeq annotation**: [thesis p9] "To ensure the consistency of gene annotation"; [thesis p31] "To maintain consistency across downstream analyses and visualizations, gene models predicted by AUGUSTUS were uniformly applied". Thesis p18 and p31 also acknowledge that disagreements between AUGUSTUS and RefSeq cause misclassifications (Fig 10). [code] The InterPro step takes protein sequences straight from the comment lines of the AUGUSTUS GFF3 (`# protein sequence = [...]`, `load_clinker_csv.py:360`); the RefSeq annotation is only used to attach locus_tag and protein IDs to candidate genes.
[guess] In AUGUSTUS `--gff3=off` output, column 9 of transcript rows is just `g123.t1` (the comment at `load_reference.py:126` says so, and the code relies on it). To verify: inspect the real output in phase 2.

## 3.3 Depth and intermediate-depth regions (`depth_calculation.py`)

1. `bedtools genomecov -ibam BAM -d` (`:17`) → depth at every reference base (positions with depth 0 included).
2. `filter_depth_to_bed()` (`:87`): keeps `lower_limit ≤ depth ≤ upper_limit` (`:101`, closed interval).
3. `bedtools merge -d 2 -i filtered_nucleotides.bed` (`:116`).
4. `filter_region_length()` (`:128`): keeps regions with length > 200.
5. `filter_region_nucleotides()` (`:188`): takes the bases inside those regions from the per-base depth.
6. `calculate_average_depth()` (`:30`) runs twice:
   - on **all bases** → `mean_depth_gene.txt`: mean depth of each AUGUSTUS transcript (used later to check whether flanking genes look "normal");
   - on **bases inside intermediate-depth regions** → `mean_depth_region.txt`: for each transcript, the mean depth of its "intermediate-depth bases" and the number of such bases (= overlap length with the candidate regions).

**Biological meaning**:
- Depth ≈ N: almost every strain has this sequence (conserved region).
- Depth ≈ 0: almost none have it (reference-specific insertion, or unalignable).
- Depth between 20% and 80%: only some strains align. [thesis p10] This window "reflects the intermediate frequency of the reference idiomorph". [thesis p15, p28] Besides highly divergent idiomorphs, **gene presence/absence polymorphisms and transposon insertions (e.g. Starships)** are picked up too, and the thesis lists them as candidate results.
- [thesis p31] Known limitation: if a divergent allele aligns as an "insertion", depth does not drop and the locus is missed.
- [docs] Without `-split`, `genomecov` counts deletions in an alignment (CIGAR `D`) as covered ([bedtools genomecov docs](https://bedtools.readthedocs.io/en/latest/content/tools/genomecov.html)). [guess] So small deletions in asm5 alignments do not lower depth; only breaks in the alignment do.
- The 2 bp merge gap and the 200 bp minimum length remove noise from isolated bases and keep only contiguous signal.

## 3.4 Candidate genes → candidate regions (`merge_region.py`)

1. `process_data_augustus()` (`:2`) reads `mean_depth_region.txt` and uses column 9 (the AUGUSTUS attribute, e.g. `g123.t1`) as `id`.
2. `filter_candidate()` (`:46`):
   - transcript length `end-start > 300` (`:61`);
   - number of overlapping intermediate-depth bases `≥ 100` (`:66`);
   - mean depth of the overlapping bases `lower < depth < upper` (`:70`, **open interval**; since those bases already lie in the closed interval this almost always holds and only excludes genes whose mean is exactly on a bound).
3. `merge_candidate_position()` (`:123`): walks the candidate genes of each chromosome in order. If the rank of the next candidate gene (its index in the AUGUSTUS transcript list) differs from the rank of the last gene of the current region by ≤ 2 (`:204`), it joins the same region, i.e. **adjacent, or separated by one gene**. Region name = `first gene-last gene`, e.g. `g3347.t1-g3348.t1`.

**Biological meaning**: [thesis p14, Fig 4C/E] one candidate locus can hold several genes, e.g. the two mat genes at the A. fumigatus mating-type locus, or the example with 2 genes in the reference allele vs 4 genes in the divergent allele. That is why adjacent candidate genes are combined into one "locus". The thesis does not say why one intervening gene is allowed. [guess] It tolerates a gene in the middle whose depth happens to fall outside the window.

## 3.5 Validating candidate regions: anchors and allele groups (`analyze_position.py`)

For each candidate region (`analyze_all_candidate_position()`, `:633`):

1. **Flanking genes** `find_position_seq()` (`:219`): takes 5 upstream and 5 downstream genes of the candidate region from the AUGUSTUS transcript list (**the upstream window has an off-by-one error, see issue B1**).
2. **Flank depth check** `filter_up_down_depth()` (`:299`): the region is dropped unless the mean depth of the 5 upstream genes ≥ `lower_limit` **or** that of the downstream genes ≥ `lower_limit` [code]. Thesis p10-11 gives the reason that such regions are "highly complex … difficult to interpret"; whether the thesis's "or" means the same as the code's "or" is discussed in `07` #12.
3. **Alignment lookup** `find_candidate_align()` (`:329`) uses `pysam.fetch` to find which assemblies fully cover the candidate region and each of the 10 flanking genes (`extract_align_seq()`, `:27`):
   - the alignment must span the whole interval (`:58-60`);
   - the length of the interval projected onto the read is ≥ 90% of the reference interval length (`:86`);
   - `find_read_coordinate()` (`:103`) converts reference coordinates to assembly coordinates through the CIGAR (reverse-strand alignments are converted back to forward-strand coordinates).
4. **Grouping**: assemblies that fully cover the candidate region = **ref_allele group** (same allele as the reference); every other assembly in the list = **diver_allele group** (divergent allele; note that it also includes strains where the region is simply deleted or the assembly is broken).
5. **Anchors** `find_up_down_loci_one_status()` (`:451`): for each assembly, in the upstream window, start from the **farthest gene** and take the first gene it covers; same downstream. The upstream and downstream anchors must lie on the **same contig** of that assembly. The anchor-to-anchor distance in the assembly (`read_interval`) is compared with the reference distance (`ref_interval`); the assembly is kept only if `|ref-read|/ref < 250%` (`:587`).
6. **Count checks**: the total number of assemblies with valid anchors in both groups ≥ `0.3N` (`:689`), and each group ≥ `0.1N` (`:695`). Both groups must be non-empty (`:682`).

**Biological meaning**:
- [thesis p11] The candidate region is highly divergent and cannot be located directly in other assemblies, so genes on both sides that do align are used as anchors to find the matching position (Fig 2A-B).
- [thesis p10-11] Regions with very low flank depth are "typically highly complex genomic regions that are difficult to interpret" and are excluded (for the difference from the code's "or" logic see `07_paper_code_mapping.md` #12).
- [thesis p11] Regions where fewer than 30% of assemblies have reference genes on both sides are excluded.
- The thesis gives **no reason** for the same-contig rule, the <250% distance rule, the ≥0.1N per group rule and the ≥90% aligned-length rule. [guess] They exclude, respectively: strains whose assembly breaks inside the candidate region; anchors placed on a repeat copy elsewhere; loci with only one allele type; "falsely complete" alignments with large deletions. To verify: in phase 2 count how many regions/strains each rule removes and look at a few clinker plots.

## 3.6 Candidate tables (`make_outputs.py`, `sta_summary.py`)

- `find_region_gene()` (`:13`): region → overlapping RefSeq mRNAs (locus_tag) and AUGUSTUS transcripts → `genomic_region_genes.csv`, plus the deduplicated locus_tag list `all_candidate_genes.txt` (input for GO enrichment).
- `extract_candidates()` (`:617`): one row per candidate AUGUSTUS gene inside a validated region, with RefSeq gene/protein IDs, depth and depth fraction → `{species}_final_candidates.xlsx`.
- `prepare_statistic_data()` (`sta_summary.py:73`): depth histogram and the gene depth table with `depth_percentage`, for plotting.

## 3.7 Sequence extraction + clinker plots

1. `find_allele_sequence_inbetween()` (`make_outputs.py:258`): for each group, `random.sample` picks ≤7 assemblies (**no random seed**). Sequences are extracted with Biopython at the anchor coordinates ±5 kb, reverse-complemented for reverse alignments, and written as `{region}__{acc}__{contig}__{s}-{e}__{ref_allele|diver_allele}.fa`.
2. `annotate_file_path()` (`:131`): runs `augustus --species=X --gff3=on` on every `.fa` to produce a `.gff3` with the same name.
3. The same reference segment (from the first gene of the upstream window to the last gene of the downstream window, ±5 kb) is extracted twice: `ref_AUGUSTUS` with the AUGUSTUS annotation and `ref_RefSeq` with the RefSeq annotation (`:457, :477`).
4. `run_clinker_visualization()` (`visualization_clinker.py:4`):
   ```
   clinker --force {region}/*.gff3 -p results/clinker_results/{region}_plot.html -i 0.3
   ```
   [docs] When clinker reads GFF3 it needs a FASTA with the same name in the same directory ([clinker README](https://github.com/gamcil/clinker)); `-i` is the minimum alignment identity (default 0.3); `-p path` writes a standalone HTML; `--force` overwrites existing output. [thesis p14, Fig 3 legend] Links with identity <30% are not shown.

## 3.8 Idiomorph extraction and InterPro annotation (`make_outputs.py:744`, `load_clinker_csv.py`)

1. `extract_sequences_interpro()`: for each group, adds up to 8 more random assemblies that were not picked before (total ≤15), extracts and annotates them the same way, then copies in the files from 3.7.
2. `run_clinker_data()`: `clinker --force *.gff3 -o {region}_data.txt -i 0.01`, exporting the pairwise alignment table.
3. `load_clinker_csv()`: flattens the clinker text table into a CSV (each pair is written twice, once in each direction).
4. `analyze_clinker_results()` → `search_ref_gene()` (`:150`): looks only at "reference AUGUSTUS segment vs other assembly" alignments. Starting from the first candidate gene and moving upstream (gene names in reverse order), and from the last candidate gene moving downstream, it tries at most 4 reference genes and takes the first one that
   "has a homolog with identity ≥0.85 in ≥60% of the ref-group assemblies and in ≥60% of the diver-group assemblies" as the **conserved anchor**. It then uses identity ≥0.4 to find the matching homolog in each assembly.
5. `find_intermediate()` (`:215`): in each assembly, the genes between the upstream and downstream anchors form that strain's idiomorph gene set.
6. `extract_aminoacid()` (`:314`): takes protein sequences from the comment lines of that assembly's AUGUSTUS GFF3 (`# protein sequence = [...]`).
7. `interpro_annotation()` (`:445`):
   ```
   interproscan.sh -f tsv -t p -i {region}_protein.fasta --goterms -appl Pfam -b {out}
   ```
   4 processes in parallel (`:528`).
8. `output_annotation_results()` (`:674`): idiomorph genes of each assembly → Pfam domains / IPR names / GO, counted by "region × allele type × domain combination" → `results/interpro_annotation.xlsx`.

**Biological meaning**: [thesis p11] "To characterize functional differences among idiomorphs". This step answers "which genes does the divergent allele actually carry": it compares the domain content of the genes between anchors in the ref group and the diver group.
**Differences from the thesis**: the thesis gives identity >80%, >80% of assemblies, homology minimum 30% and the PROSITE database; the code uses 0.85, 0.6, 0.4 and Pfam (see `07_paper_code_mapping.md` #27, #29, #31). Per Zhaoqi Leng's decision, the code values are kept.

## 3.9 External tools

| Tool | Step | Command / parameters | Code location |
|---|---|---|---|
| NCBI `datasets` | Download | `download genome accession {acc} --filename …`; the reference adds `--include genome,gff3` | `prepare_alignment.py:49,151` |
| minimap2 | Alignment | `-ax asm5 --secondary=no` | `prepare_alignment.py:270` |
| samtools | BAM | `view -bS -`, `sort -o`, `index`, `faidx` | `prepare_alignment.py:271-281`, `run_analysis.py:89` |
| bedtools | Depth | `genomecov -ibam -d`; `merge -d 2` | `depth_calculation.py:17,116` |
| AUGUSTUS | Annotation | `--species=X --gff3=on/off` | `make_outputs.py:118` |
| pysam | Alignment lookup | `AlignmentFile.fetch(seq, start, end)` | `analyze_position.py:47-49` |
| Biopython | Sequence extraction | `SeqIO.parse`, `reverse_complement` | `make_outputs.py:166-179` |
| clinker | Plot / alignment | `--force -p html -i 0.3`; `--force -o txt -i 0.01` | `visualization_clinker.py:54,116` |
| InterProScan | Domains | `-f tsv -t p --goterms -appl Pfam -b` | `load_clinker_csv.py:461` |
| gffread / eggNOG-mapper | GO background (standalone script) | `gffread -y`; `emapper.py --cpu 8 --go_evidence all` | `go_annotation.py:99,117` |

Python version: [code + PEP 701; verified to parse under 3.13] `merge_region.py:207` nests same-type quotes inside an f-string, `f"{merged_data["start_gene"]}-…"`, which only Python ≥ 3.12 can parse (PEP 701). [thesis p9] The thesis used Python 3.13.7; phase 2 uses the same version.
