# 2. Data flow

Notation: `B = {base_path}`, `M = {base_path}/{species}`, `REF = {reference_genome}` (e.g. `GCF_000002655.1`), `N` = number of non-empty lines in the assembly list.
All paths are built with f-strings in `run_analysis.py:56-72` and later; there is no configuration file.

File names, directories, and the content of files written by the Python code come from reading the code [code]. The formats of files written by external tools (AUGUSTUS GFF/GFF3, the clinker `-o` text table, InterProScan TSV) are inferred from the code that parses them **[guess]**; phase 2 checks them against real output.

## 2.1 Overview

```mermaid
flowchart TD
    classDef input fill:#e3f2fd,stroke:#1565c0
    classDef out fill:#e8f5e9,stroke:#2e7d32
    classDef tool fill:#fff3e0,stroke:#ef6c00

    IN1["B/genome_accessions/{species}.txt<br/>prepared by hand: one GCA/GCF accession per line"]:::input
    IN2["--reference_genome REF<br/>(RefSeq GCF accession)"]:::input

    IN1 --> DL1(["datasets download genome"]):::tool
    DL1 --> FA["M/genome_assemblies/{acc}_{acc}_{asm}_genomic.fna<br/>FASTA; headers renamed to '{acc}_{acc}_{asm}_' + original name"]
    IN2 --> DL2(["datasets download genome --include genome,gff3"]):::tool
    DL2 --> RFA["M/reference_genome/REF_genomic.fna"]
    DL2 --> RGFF["M/reference_genome/REF_genomic.gff<br/>RefSeq GFF3"]

    FA --> MM(["minimap2 -ax asm5 --secondary=no<br/>| samtools view -bS | samtools sort<br/>samtools index"]):::tool
    RFA --> MM
    MM --> BAM["M/alignment/alignment_{species}.sorted.bam (+.bai)<br/>each 'read' = one contig/segment of an assembly"]

    RFA --> AUG(["augustus --species=X<br/>once with --gff3=off, once with --gff3=on"]):::tool
    AUG --> AGFF["M/reference_genome/REF_genomic_AUGUSTUS.gff<br/>(GTF-like; transcript attribute column = 'g123.t1')"]
    AUG --> AGFF3["M/reference_genome/REF_genomic_AUGUSTUS.gff3<br/>(protein sequences in comment lines)"]
    RFA --> FAI(["samtools faidx"]):::tool --> RFAI["REF_genomic.fna.fai"]

    RGFF --> F1["REF_genomic_mRNA.gff<br/>only column 3 = mRNA"]
    AGFF --> F2["REF_genomic_AUGUSTUS_transcript.gff<br/>only column 3 = transcript"]
    RGFF --> IDD["M/reference_genome/REF_id_dict.csv<br/>protein_id, gene_id(locus_tag), mrna_id"]

    BAM --> GC(["bedtools genomecov -ibam -d"]):::tool
    GC --> BD["M/depth_calculation/tmp/single_nucleotides_depth.txt<br/>chrom  pos(1-based)  depth — one line per base"]

    BD --> FN["tmp/filtered_nucleotides.bed<br/>bases with 0.2N ≤ depth ≤ 0.8N (BED)"]
    FN --> BM(["bedtools merge -d 2"]):::tool --> MG["tmp/merged_genomic_region.bed"]
    MG --> FG["tmp/filtered_genomic_region.bed<br/>chrom start end len, len > 200"]
    FG --> FRN["tmp/filtered_region_nucleotides.txt<br/>per-base depth inside those regions (same format as BD)"]
    BD --> FRN

    BD --> MDG["M/depth_calculation/mean_depth_gene.txt<br/>9 columns of F2 + mean depth + covered bases<br/>(all bases)"]
    F2 --> MDG
    FRN --> MDR["M/depth_calculation/mean_depth_region.txt<br/>same format, intermediate-depth bases only<br/>→ column 11 = overlap between gene and candidate region"]
    F2 --> MDR

    MDR --> CM["in memory: candidate_data (candidate genes)<br/>candidate_merge (merged candidate regions)"]
    F2 --> CM
    CM --> AP(["pysam queries on the BAM:<br/>candidate region + 5 AUGUSTUS genes on each side"]):::tool
    BAM --> AP
    MDG --> AP
    IN1 --> AP
    AP --> JS["M/temp/candidate_data_summary.json<br/>each region that passed: position, flanking genes,<br/>anchor coordinates of every assembly in the ref/diver groups"]

    JS --> RGC["M/results/genomic_region_genes.csv<br/>region → overlapping RefSeq/AUGUSTUS genes"]:::out
    JS --> CG["M/go_analysis/all_candidate_genes.txt<br/>candidate RefSeq locus_tags"]:::out
    JS --> XL["M/results/{species}_final_candidates.xlsx<br/>one row per candidate gene: region, RefSeq gene/protein, depth, depth ratio"]:::out
    F1 --> RGC
    IDD --> XL
    RFAI --> XL

    BD --> ST["M/statistics_data/<br/>depth_hist.csv, filtered_gene_depth.csv,<br/>all_gene_depth.csv + copies of XL / RGC / CG"]:::out
    MDR --> ST
    MDG --> ST

    JS --> EX["M/extract_sequences/clinker_visualization/{region}/<br/>{region}__{acc}__{contig}__{s}-{e}__ref_allele|diver_allele.fa (+ AUGUSTUS .gff3)<br/>{region}__REF__{chr}__{s}-{e}__ref_AUGUSTUS.fa/.gff3<br/>{region}__REF__{chr}__{s}-{e}__ref_RefSeq.fa/.gff3"]
    FA --> EX
    RFA --> EX
    AGFF3 --> EX
    RGFF --> EX
    EX --> CL1(["clinker --force *.gff3 -p -i 0.3"]):::tool --> HTML["M/results/clinker_results/{region}_plot.html"]:::out

    EX --> EX2["M/extract_sequences/clinker_interpro/{region}/<br/>up to 8 more random assemblies per group + copies of all files above"]
    FA --> EX2
    EX2 --> CL2(["clinker --force *.gff3 -o -i 0.01"]):::tool --> CT["M/interpro_analysis/clinker_comparison/{region}_data.txt<br/>pairwise gene alignment table (Query Target Identity Similarity)"]
    CT --> TR["M/interpro_analysis/transformed_clinker_data/{region}_data_transformed.csv"]
    TR --> PR["M/extract_sequences/clinker_visualization/protein_extraction/{region}_protein.fasta<br/>proteins of the genes between the anchors (from AUGUSTUS gff3 comment lines)"]
    EX2 --> PR
    PR --> IPS(["interproscan.sh -f tsv -t p --goterms -appl Pfam"]):::tool
    IPS --> IPT["…/protein_extraction/interpro_annotation/{region}_protein.tsv"]
    IPT --> FIN["M/results/interpro_annotation.xlsx<br/>region × allele type × Pfam domain combination → assembly list and count"]:::out
    XL --> FIN
```

## 2.2 Intermediate files

| # | File (relative to `M/`) | Format | Content | Written by |
|---|---|---|---|---|
| 0 | `B/genome_accessions/{species}.txt` | txt | One assembly accession per line, **prepared by hand** | input |
| 1 | `genome_assemblies/{acc}_{original file name}` | FASTA | Assembly sequences; headers prefixed with `{acc}_{acc}_{asm}_` so the source assembly can be recovered from BAM read names | `prepare_alignment.py:14,77` |
| 2 | `reference_genome/REF_genomic.fna` / `.gff` | FASTA / GFF3 | Reference genome and RefSeq annotation | `prepare_alignment.py:120` |
| 3 | `reference_genome/REF_genomic_AUGUSTUS.gff` / `.gff3` | AUGUSTUS GTF-like / GFF3 | AUGUSTUS re-annotation of the reference. Every later "gene" means one of these transcripts (`g123.t1`) | `make_outputs.py:98` |
| 4 | `reference_genome/REF_genomic_mRNA.gff`, `…_AUGUSTUS_transcript.gff` | GFF | Only mRNA / transcript lines | `prepare_alignment.py:194` |
| 5 | `reference_genome/REF_id_dict.csv` | CSV | `protein_id, gene_id, mrna_id`, from RefSeq CDS lines | `load_reference.py:169` |
| 6 | `alignment/alignment_{species}.sorted.bam` | BAM | Whole-genome alignment of every assembly to the reference | `prepare_alignment.py:235` |
| 7 | `depth_calculation/tmp/single_nucleotides_depth.txt` | TSV, 3 columns | How many alignments cover each reference base ≈ how many assemblies carry that sequence | `depth_calculation.py:5` |
| 8 | `depth_calculation/tmp/filtered_nucleotides.bed` | BED | Single bases with depth in `[0.2N, 0.8N]` | `depth_calculation.py:87` |
| 9 | `depth_calculation/tmp/merged_genomic_region.bed` | BED | Bases ≤2 bp apart merged into intervals | `depth_calculation.py:107` |
| 10 | `depth_calculation/tmp/filtered_genomic_region.bed` | BED + length | Intervals longer than 200 | `depth_calculation.py:128` |
| 11 | `depth_calculation/tmp/filtered_region_nucleotides.txt` | TSV, 3 columns | Bases of #7 that fall inside #10 | `depth_calculation.py:188` |
| 12 | `depth_calculation/mean_depth_gene.txt` | 9 GFF columns + depth + bases | Mean depth of each AUGUSTUS transcript (all bases) | `depth_calculation.py:30` |
| 13 | `depth_calculation/mean_depth_region.txt` | same | Mean depth and count of the intermediate-depth bases in each transcript | `depth_calculation.py:30` |
| 14 | `temp/candidate_data_summary.json` | JSON | Regions that passed every filter: `region_name`, `position_info` (region coordinates + flanking gene lists), `up_down_loci` (for each assembly in the ref/diver groups: anchor genes, contig, coordinates, orientation, interval difference) | `run_analysis.py:203` |
| 15 | `results/genomic_region_genes.csv` | CSV | Region → RefSeq genes and AUGUSTUS genes | `make_outputs.py:13` |
| 16 | `go_analysis/all_candidate_genes.txt` | txt | All candidate RefSeq locus_tags (deduplicated) | `make_outputs.py:13` |
| 17 | `results/{species}_final_candidates.xlsx` | Excel | **Main candidate table**: one row per candidate AUGUSTUS gene with region, RefSeq gene/protein IDs, chromosome length, coordinates, length, mean depth, depth ratio | `make_outputs.py:617` |
| 18 | `statistics_data/*` | CSV | Depth histogram, gene depth tables (with depth_percentage), copies of #15-17 | `sta_summary.py:73` |
| 19 | `extract_sequences/clinker_visualization/{region}/*.fa, *.gff3` | FASTA + GFF3 | Per region: sequences between the anchors (+5 kb each side) for ≤7 ref-group and ≤7 diver-group assemblies, plus the same reference segment twice (AUGUSTUS and RefSeq annotation) | `make_outputs.py:642` |
| 20 | `results/clinker_results/{region}_plot.html` | HTML | **clinker visualization** | `visualization_clinker.py:4` |
| 21 | `extract_sequences/clinker_interpro/{region}/*` | as #19 | #19 + up to 8 more assemblies per group (≤15 in total) | `make_outputs.py:744` |
| 22 | `interpro_analysis/clinker_comparison/{region}_data.txt` | clinker text table | Pairwise gene alignments between all sequences (identity, similarity) | `visualization_clinker.py:65` |
| 23 | `interpro_analysis/transformed_clinker_data/{region}_data_transformed.csv` | CSV | #22 flattened into a long table, each pair written in both directions | `load_clinker_csv.py:10` |
| 24 | `…/protein_extraction/{region}_protein.fasta` | FASTA | Protein sequences of the genes between the conserved anchors in each assembly | `load_clinker_csv.py:314` |
| 25 | `…/protein_extraction/interpro_annotation/{region}_protein.tsv` | InterProScan TSV | Pfam domains + GO | `load_clinker_csv.py:445` |
| 26 | `results/interpro_annotation.xlsx` | Excel | **Final idiomorph annotation table**: assemblies grouped by region / ref-or-diver / domain combination | `load_clinker_csv.py:674` |

Note: `filtered_region_nucleotides = M/depth_calculation/filtered_region_nucleotides.txt` defined at `run_analysis.py:72` is never used; the real file is under `tmp/` (#11).

## 2.3 Final outputs

| What you asked for | File |
|---|---|
| Candidate region table | `results/{species}_final_candidates.xlsx` (per gene), `results/genomic_region_genes.csv` (per region) |
| clinker results | `results/clinker_results/{region}_plot.html` (plots), `interpro_analysis/clinker_comparison/{region}_data.txt` (alignment values) |
| Idiomorph functional annotation | `results/interpro_annotation.xlsx` |
