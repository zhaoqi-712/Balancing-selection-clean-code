# 4. `run_analysis.py` parameters

Defined at `run_analysis.py:290-346`. This table comes from reading the code [code]; example values come from the old launcher `not_used/2_aspergillus_fumigatus.py` in the original repository. Only 9 arguments are exposed on the command line; every numeric threshold (see `03_pipeline_logic.md` §3.0) is hard-coded in `run_whole_analysis()` and cannot be changed from the command line.

## 4.1 Command-line arguments

| Argument | Required | Default | Meaning | Example value (A. fumigatus) |
|---|---|---|---|---|
| `--reference_genome` | yes | — | Reference assembly accession. Must be a **RefSeq GCF**, because the `locus_tag` and `protein_id` attributes of the RefSeq GFF are needed. Also used to build the reference file names | `GCF_000002655.1` (from the old launcher `not_used/2_aspergillus_fumigatus.py:9`; [guess] this is Af293 / ASM265v1, to be checked against NCBI in phase 2) |
| `--species` | yes | — | Species name, used for the directory `{base_path}/{species}/`, the assembly list `genome_accessions/{species}.txt`, the BAM name and result file names | `aspergillus_fumigatus` |
| `--augustus_species` | yes | — | AUGUSTUS `--species` training set (`augustus --species=help` lists them) | `aspergillus_fumigatus` (value in the old launcher; [guess] AUGUSTUS ships this training set, to be checked in phase 2) |
| `--type_annotation_ref` | no | `mRNA` | Feature type in column 3 of the RefSeq GFF that counts as a "gene" | `mRNA` |
| `--type_annotation_augustus` | no | `transcript` | Feature type in column 3 of the AUGUSTUS GFF that counts as a "gene" | `transcript` |
| `--ID_ref_label` | no | `locus_tag` | Attribute key used as the gene ID in the RefSeq GFF | `locus_tag` (gives `AFUA_1G00100`) |
| `--ID_augustus_label` | no | `gene_id` | ID key in the AUGUSTUS GFF. **Has no effect**: `read_gff_augustus()` uses the whole attribute column as the ID (`load_reference.py:126`) | `gene_id` |
| `--key_words` | no | `None` | Keywords that must all appear in a GFF row for it to be kept (applies to both the RefSeq and AUGUSTUS GFF) | not set; or `protein_coding` |
| `--base_path` | yes | — | Working root directory. `{base_path}/genome_accessions/{species}.txt` must exist beforehand | `/scratch/martinlab/zhaoqi/balancing_selection/test` (the phase 2 test directory) |

## 4.2 Inputs that must exist before running

| File | Content |
|---|---|
| `{base_path}/genome_accessions/{species}.txt` | One assembly accession per line (`GCA_…` or `GCF_…`), no header. The number of lines is N, which sets every depth threshold |

## 4.3 Example

```bash
python run_analysis.py \
  --reference_genome GCF_000002655.1 \
  --species aspergillus_fumigatus \
  --augustus_species aspergillus_fumigatus \
  --base_path /scratch/martinlab/zhaoqi/balancing_selection/test
```

## 4.4 Hidden parameters (hard-coded in the function body; phase 3 moves them into a YAML config)

| Name | Value | Location |
|---|---|---|
| `up_num` / `down_num` | 5 / 5 | `run_analysis.py:106-107` |
| `assembly_num` / `assembly_num_interpro` | 7 / 15 | `:108-109` |
| `lower_limit` / `upper_limit` | 0.2N / 0.8N | `:112-113` |
| `minimal_alignment` | 0.3N | `:117` |
| `extend` | 5000 | `:120` |
| `min_length_gene` | 300 | `:121` |
| `min_length_region` | 200 | `:124` |
| `base_interval` | "2" | `:125` |
| `min_overlap` | 100 | `:126` |
| `identity_visualization` | "0.3" | `:128` |
| `high_threshold` / `basic_threshold` / `ratio_threhold` | 0.85 / 0.4 / 0.6 | `:267-271` |
| clinker data export identity | "0.01" | `:283` |
| Maximum interval-length difference | 250% | `analyze_position.py:606,609` |
| Minimum aligned length | 0.9 × reference length | `analyze_position.py:86` |
| Maximum genes tried for an anchor | 4 | `load_clinker_csv.py:185` |
| InterProScan parallel processes | 4 | `load_clinker_csv.py:528` |
| `transfer_id`, `low_threshold` | True, 0.6 | `:122`, `:269` (unused) |
| Random seed | none | `analyze_position.py:393`, `make_outputs.py` via `random.sample` |
