# 1. Code structure (call graph)

Everything in this file comes from reading the code [code]. Statements such as "never called" were checked with `grep` over imports and call sites.

Scope: `extract_allele/Scripts/input_merged_region/` in the original repository `BenAuxier/long_term_balancing` (commit `f7ffb5a`).
The directory is self-contained: every import points to a module in the same directory, and nothing in
`input_gene_region/` or `not used/` is called. External dependencies are Python packages (pandas, pysam, Biopython, openpyxl)
and command-line tools (datasets, minimap2, samtools, bedtools, AUGUSTUS, clinker, InterProScan).

## 1.1 Files and their roles

| File | Lines | Role | Used by the main pipeline? |
|---|---:|---|---|
| `run_analysis.py` | 366 | **Main entry point.** argparse → `run_whole_analysis()`, which chains every step | ✅ entry |
| `prepare_alignment.py` | 359 | Downloads the reference and assemblies, renames FASTA headers, runs minimap2, filters GFF, calls AUGUSTUS on the reference | ✅ |
| `depth_calculation.py` | 309 | Per-base depth with bedtools genomecov, intermediate-depth filtering, merging into regions, mean depth per gene | ✅ |
| `load_reference.py` | 236 | GFF readers (separate RefSeq and AUGUSTUS parsers), ID lookup table | ✅ |
| `merge_region.py` | 257 | Reads depth results, filters candidate genes, merges them into candidate regions by gene rank | ✅ |
| `analyze_position.py` | 712 | Per candidate region: 5 upstream / 5 downstream genes, which assemblies align (pysam), ref/divergent grouping, anchors | ✅ |
| `make_outputs.py` | 808 | Candidate tables (CSV/XLSX), extracts region sequences from each assembly, runs AUGUSTUS, extracts the reference segment as fa+gff3 | ✅ |
| `visualization_clinker.py` | 129 | Runs clinker per candidate region: once for the HTML plot, once for the alignment table | ✅ |
| `load_clinker_csv.py` | 1013 | Parses clinker tables, finds conserved flanking genes, extracts proteins in between, runs InterProScan, writes an Excel summary | ✅ (the tail, e.g. `extract_domain_info`, is only used in `__main__`) |
| `sta_summary.py` | 138 | Depth histogram and per-gene depth CSVs for plotting; copies result files | ✅ |
| `doublecheck_alignment.py` | 70 | Re-aligns extracted sequences to the reference | ❌ imported but never called; the call inside has a wrong signature |
| `go_annotation.py` | 296 | gffread proteome → eggNOG-mapper → GO terms (GO enrichment background, thesis §2.3) | ❌ standalone script |
| `a_validate_tool.py` | 540 | Subsampling validation (10–300 genomes × 12 replicates), sensitivity/FDR (thesis §2.2) | ❌ standalone script |
| `test_script.py` | 298 | Old copy of `run_analysis.py`, nearly identical line by line | ❌ duplicate |
| `identify_het_gene.py` | 28 | Only path variables in `__main__`, no logic | ❌ dead code |
| `not_used/*.py` | — | Old per-species launchers (hard-coded parameters, then `run_whole_analysis`) and debug scripts | ❌ |

## 1.2 Module-level call graph

```mermaid
flowchart LR
    RA["run_analysis.py<br/>__main__ → run_whole_analysis()"]

    PA[prepare_alignment.py]
    DC[depth_calculation.py]
    LR[load_reference.py]
    MR[merge_region.py]
    AP[analyze_position.py]
    MO[make_outputs.py]
    VC[visualization_clinker.py]
    LC[load_clinker_csv.py]
    SS[sta_summary.py]
    DA["doublecheck_alignment.py<br/>(imported, never called)"]

    RA --> PA & DC & LR & MR & AP & MO & VC & LC & SS
    RA -.-> DA
    PA -->|run_augustus_on_fasta| MO
    AP -->|dict_gene_data| MR
    MO -->|read_gff, read_gff_augustus| LR
    MO -->|random_select_assembly| AP
    DA -->|align_assemblies_to_reference| PA

    subgraph standalone["Standalone scripts (not in the main pipeline)"]
        GO[go_annotation.py] --> LR
        GO --> LC
        VT[a_validate_tool.py] --> PA & DC & MR & LR & AP & MO & SS
        TS["test_script.py<br/>(copy of run_analysis)"]
        HG[identify_het_gene.py]
    end

    classDef dead fill:#eee,stroke:#999,color:#666
    class DA,TS,HG dead
```

Dependency chain to watch: `prepare_alignment` → `make_outputs` → `analyze_position` → `merge_region`, and
`make_outputs` also imports `load_reference`. There is no actual cycle today, but `run_augustus_on_fasta`
lives in `make_outputs.py` although the preparation step calls it. Phase 3 should move it to `utils/` or an `annotation.py`.

## 1.3 Function-level call tree (main pipeline, in execution order)

```mermaid
flowchart TD
    M["run_analysis.py:290 __main__<br/>argparse"] --> W["run_whole_analysis()<br/>run_analysis.py:36"]

    W --> S1["(1) prepare_analyze_alignment()<br/>prepare_alignment.py:287"]
    S1 --> S1a["download_genomes()  :14<br/>datasets download genome"]
    S1 --> S1b["modify_name_path() :109<br/>→ process_fna_file() :77<br/>prefix every sequence name with the assembly"]
    S1 --> S1c["download_reference_genome() :120<br/>datasets … --include genome,gff3"]
    S1 --> S1d["align_assemblies_to_reference() :235<br/>minimap2 | samtools sort; samtools index"]

    W --> S2["prepare_augustus_reference()<br/>prepare_alignment.py:304"]
    S2 --> S2a["run_augustus_on_fasta() ×2<br/>make_outputs.py:98<br/>(once with --gff3=off, once with --gff3=on)"]
    W --> S3["samtools faidx ref  (run_analysis.py:89)"]
    W --> S4["extract_annotations() ×2<br/>prepare_alignment.py:194<br/>RefSeq→mRNA; AUGUSTUS→transcript"]
    W --> S5["count_gff_features() load_reference.py:6<br/>calculate_genome_number() prepare_alignment.py:9"]

    W --> D["(2) calculate_depth_all()<br/>depth_calculation.py:254"]
    D --> D1["calculate_base_depth() :5<br/>bedtools genomecov -d"]
    D --> D2["calculate_average_depth() :30<br/>all bases → mean_depth_gene.txt"]
    D --> D3["create_filter_region_nucleotides() :221"]
    D3 --> D3a["filter_depth_to_bed() :87"]
    D3 --> D3b["merge_nucleotides() :107<br/>bedtools merge -d 2"]
    D3 --> D3c["filter_region_length() :128"]
    D3 --> D3d["filter_region_nucleotides() :188"]
    D --> D4["calculate_average_depth() :30<br/>intermediate-depth bases → mean_depth_region.txt"]

    W --> L["load_annotation_refseq() / load_annotation_augustus()<br/>load_reference.py:221/226<br/>→ read_gff / read_gff_augustus → annotation_rank → read_gff_dict"]
    W --> L2["create_ID_dictionary() :169 → csv_to_dict() :201"]

    W --> R["(3) process_data_augustus()  merge_region.py:2<br/>process_merging() :229"]
    R --> R1["filter_candidate() :46"]
    R --> R2["candidate_position_dict() :89"]
    R --> R3["merge_candidate_position() :123"]

    W --> A["(4) analyze_all_candidate_position()<br/>analyze_position.py:633"]
    A --> A1["find_position_seq() :219"]
    A --> A2["filter_up_down_depth() :299"]
    A --> A3["find_candidate_align() :329<br/>→ extract_align_seq() :27 (pysam)<br/>→ find_read_coordinate() :103"]
    A --> A4["find_candidate_involvement() :429"]
    A --> A5["find_up_down_loci() :601<br/>→ find_up_down_loci_one_status() :451<br/>→ filter_up_down_loci() :587"]
    A --> A6["count_aligned_reads() :618"]
    W --> J["save_json / load_json<br/>temp/candidate_data_summary.json"]

    W --> O1["find_region_gene()  make_outputs.py:13"]
    W --> O2["extract_candidates() make_outputs.py:617<br/>→ find_final_candidates() → save_final_candidates()"]
    W --> O3["prepare_statistic_data() sta_summary.py:73"]

    W --> E["extract_sequences() make_outputs.py:642"]
    E --> E1["find_allele_sequence_inbetween() :258<br/>→ extract_region_seq() :203<br/>→ random_select_assembly() (analyze_position.py:373)<br/>→ extract_allele_sequence() :150"]
    E --> E2["annotate_file_path() :131 → AUGUSTUS --gff3=on"]
    E --> E3["extract_reference_allele_augustus() :477<br/>extract_reference_allele_ref() :457"]
    W --> V["run_clinker_visualization()<br/>visualization_clinker.py:4  (clinker -p -i 0.3)"]

    W --> X["(5) extract_sequences_interpro() make_outputs.py:744"]
    X --> X1["check_sequence() :677"]
    X --> X2["extract_sequence_interpro() :291"]
    X --> X3["annotate_file_path() (AUGUSTUS)"]
    X --> X4["copy_sequences() :723"]
    W --> V2["run_clinker_data()<br/>visualization_clinker.py:65 (clinker -o -i 0.01)"]
    W --> I["analysis_interpro() load_clinker_csv.py:783"]
    I --> I1["transform_clinker_results() :92 → load_clinker_csv() :10"]
    I --> I2["extract_all_sequences() :470<br/>→ analyze_clinker_results() :382<br/>→ analyze_ref_gene() :241 → search_ref_gene() :150<br/>→ count_similar_genes() :113 / find_intermediate() :215<br/>→ extract_aminoacid() :314"]
    I --> I3["interpro_all_sequences() :516<br/>→ interpro_annotation() :445 (4 parallel processes)"]
    I --> I4["build_region_to_genes() :641"]
    I --> I5["output_annotation_results() :674<br/>→ load_interpro / interpro_data_dict / analyze_annotation"]
```

## 1.4 Entry points

| Entry point | Usage | Notes |
|---|---|---|
| `run_analysis.py` `__main__` | `python run_analysis.py --reference_genome GCF_000002655.1 --species aspergillus_fumigatus --augustus_species aspergillus_fumigatus --base_path /path` | Main pipeline; parameters in `04_run_analysis_parameters.md` |
| `go_annotation.py` `__main__` | `python go_annotation.py --reference_genome … --species …` | GO background annotation; `base_path` and the `go.obo` path are hard-coded |
| `a_validate_tool.py` `__main__` | same arguments as the main pipeline | Subsampling validation; output path hard-coded to `/lustre/BIF/nobackup/leng010/test/{species}_test` |
| `__main__` of the other modules | — | Development snippets with hard-coded `/lustre/...` paths; most no longer run (see the issue list) |
