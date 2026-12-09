# Phase 2 assembly selection

Generated on Pegasus on 2026-12-06 (EST) with:

```bash
datasets summary genome taxon "Aspergillus fumigatus" --as-json-lines > af_report.jsonl   # datasets 18.42.0, 424 records
python scripts/select_assemblies.py af_report.jsonl --n 10 \
    --exclude-strain Af293 --exclude-accession GCF_000002655.1 --exclude-accession GCA_000002655.1 \
    --add-accession GCA_000002655.1 \
    --table assembly_selection.tsv --list test10.txt
```

Result: 424 assemblies → 10 selected, 1 added (`GCA_000002655.1`, Af293's GenBank copy), 403 eligible, 10 rejected, so the list
`data/accessions/aspergillus_fumigatus_test10.txt` has **N = 11**: 10 test strains + `GCA_000002655.1`.
The table of all 424 assemblies with their status and reason is [`assembly_selection.tsv`](assembly_selection.tsv)
(selected columns; md5 `fd57846a4c869898437c5978a9806ad6`, identical to the file on Pegasus).

**Af293's own GenBank copy (`GCA_000002655.1`) is included** (Zhaoqi Leng, 2026-12-07: include it in the depth calculation,
because more genomes give a better depth estimate). This matches the thesis-era lists (decision D5). Consequences in the
code (issue B6): it counts towards N, it aligns everywhere so it adds 1 to the depth of every reference locus, and,
because `make_outputs.py:282` excludes only the GCF accession, it is also a ref-group member in anchor counting and can be
drawn for the clinker plots and InterPro. With N = 11 the intermediate-depth window is 2.2–8.8, i.e. depths 3–8.

**Not applied**: NCBI returns no CheckM and no ANI fields for any of the 424 A. fumigatus records, so the completeness
and ANI filters did nothing. All 10 selected assemblies are Complete Genome or Chromosome level with 8–23 sequences and
27.75–29.32 Mb, close to Af293 (29.38 Mb).

## Selected (rank order)

| # | Accession | Strain | Level | Mb | Contigs | Contig N50 | BioProject | Released |
|---:|---|---|---|---:|---:|---:|---|---|
| 1 | GCA_028752205.1 | Afir964 | Complete Genome | 28.52 | 8 | 3,954,489 | PRJNA768288 | 2023-02-21 |
| 2 | GCA_028752175.1 | Afir974 | Complete Genome | 28.63 | 8 | 3,924,433 | PRJNA768288 | 2023-02-21 |
| 3 | GCA_051225625.1 | CEA10 | Complete Genome | 29.32 | 8 | 3,900,669 | PRJNA838920 | 2022-08-01 |
| 4 | GCA_040126065.1 | AF100-9B | Complete Genome | 28.30 | 8 | 3,760,025 | PRJNA1078832 | 2024-06-11 |
| 5 | GCA_058970245.1 | eAF1023 | Complete Genome | 27.75 | 8 | 3,759,138 | PRJNA1399635 | 2026-07-06 |
| 6 | GCA_040142845.1 | ATCC 42202 | Chromosome | 28.89 | 15 | 4,706,161 | PRJNA1078816 | 2024-06-13 |
| 7 | GCA_040142945.1 | B5233 | Chromosome | 28.84 | 13 | 3,948,310 | PRJNA1078823 | 2024-06-13 |
| 8 | GCA_040142885.1 | ATCC 13073 | Chromosome | 28.63 | 9 | 3,905,879 | PRJNA1078813 | 2024-06-13 |
| 9 | GCA_058972525.1 | eAF1090 | Chromosome | 28.30 | 12 | 3,891,046 | PRJNA1399639 | 2026-07-06 |
| 10 | GCA_040142975.1 | H237 | Chromosome | 29.20 | 23 | 3,846,868 | PRJNA1078831 | 2024-06-13 |

Next 10 eligible (ranks 11–20): GCA_058972625.1 (eAF1436), GCA_040167795.1 (W72310), GCA_024220425.1 (A1160),
GCA_040142855.1 (47-10), GCA_040142875.1 (08-19-02-30), GCA_040142865.1 (47-4), GCA_040167805.1 (D141),
GCA_040142955.1 (ATCC 46645), GCA_025118165.1 (IP_24), GCA_023620925.1 (M1650).

## Rejected (10)

| Reason | Accessions |
|---|---|
| No strain/isolate name (5) | GCA_949125545.1, GCA_949125165.1, GCA_949125185.1, GCA_988205085.1, GCA_988135765.1 |
| NCBI atypical (3) | GCA_986281675.1 (564 bp, "genome length too small"), GCA_049901915.1 (XC6), GCA_003069565.1 (SPS-2, 33.4 Mb) |
| Reference strain (1) | GCF_000002655.1 (its GenBank copy GCA_000002655.1 is added back with `--add-accession`) |
| Duplicate strain (1) | GCA_001643655.1 (IF1SW-F4; GCA_015586125.1 kept) |

## Notes

- **B2 (contig names with `_`)**: none of the 10 has an underscore in its GenBank sequence accessions (`CP…`, `CM…`).
  Six of them use `scaffold_N` as the submitter's sequence *name*, but NCBI FASTA headers start with the accession
  ([guess] to be confirmed with `grep '>'` after download), so the B2 fix should not change these outputs.
- **Population structure**: Afir964 and Afir974 come from the same BioProject; the others come from 8 different
  BioProjects. CEA10 is the parent of the lab strain A1160 (rank 13, not selected).
- **Reference** `GCF_000002655.1` verified on NCBI: *A. fumigatus* Af293, ASM265v1, chromosome level, paired with
  `GCA_000002655.1`, 29,384,958 bp, 8 chromosomes (`NC_007194.1`–`NC_007201.1` = `CM000169.1`–`CM000176.1`),
  RefSeq reference genome, released 2005-06-10.
