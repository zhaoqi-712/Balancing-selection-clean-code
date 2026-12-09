# Example data

A small data set that runs the whole pipeline in about two minutes. InterProScan is switched off.

The data are not stored in git. You build them once from NCBI with a script, then run the pipeline.

## 1. Build the data

From the repository root, with the balsel-legacy environment active (it provides NCBI `datasets`,
minimap2 and pysam) and internet access:

```bash
python example/build/make_example.py
```

- The script downloads the Af293 reference and 11 assemblies from NCBI into
  `example/build/downloads/` (about 360 MB).
- It writes `example/reference/ref.fna`, `example/reference/ref.gff` and `example/assemblies/*.fna`
  (about 4 MB in total).
- It compares each written file with `example/build/expected_sha256.txt` and prints `OK` or
  `MISMATCH` per file. It exits with status 1 if a file differs.
- At the end it deletes the downloads. Keep them with `--keep-downloads`; a second run then reuses them.
- On one node of the GWU Pegasus cluster it took about 30 s, downloads included, and used 0.13 GB
  of memory.

## 2. Run the pipeline

From the repository root:

```bash
bash scripts/run_balsel.sh example/example_config.yml
```

With Docker instead (see [user guide, 1.1](../docs/user_guide.md#11-with-docker-or-apptainer)):

```bash
docker run --rm -u "$(id -u):$(id -g)" -v "$PWD":/work -w /work balsel example/example_config.yml
```

## Expected result

- 2 candidate genes are merged into 1 candidate region, `g46.t1-g47.t1` (window 151,470-153,974).
  It holds the RefSeq genes AFUA_3G06160 and AFUA_3G06170 (MAT1-2-4 and MAT1-2).
- The allele groups are ref 4 and divergent 7, and no region is dropped.
- Main outputs:
  - `example_output/aspergillus_fumigatus/results/aspergillus_fumigatus_final_candidates.xlsx` (2 rows)
  - `results/genomic_region_genes.csv`
  - `results/clinker_results/g46.t1-g47.t1_plot.html`
- Measured on one node of the GWU Pegasus cluster (4 CPUs, 8 GB): 1 min 44 s in total, peak memory
  about 0.55 GB. Reference AUGUSTUS took 25 s, sequences 27 s and clinker plots 29 s.

## What the files are

- `reference/ref.fna`: a 307,035 bp window of *Aspergillus fumigatus* Af293 chromosome 3 (RefSeq
  GCF_000002655.1, NC_007196.1:1,371,636-1,678,670).
  - The window is the MAT1-2 locus (AFUA_3G06160/AFUA_3G06170, NC_007196.1:1,523,105-1,525,609)
    ±150 kb, widened so that no gene is cut, plus 1 kb on both sides.
  - The sequence is named `NC_007196.1_1371636_1678670`.
- `reference/ref.gff`: the RefSeq GFF3 features that lie fully inside the window (968 lines).
  - Coordinates are relative to the window: window position = chromosome position - 1,371,635.
- `assemblies/*.fna`: the matching region of 11 GenBank assemblies, namely the 10 strains of the
  phase 2 test set plus the GenBank copy of Af293.
  - Each assembly was aligned to `ref.fna` with `minimap2 -x asm5 --secondary=no`. On the contig with
    the most matching bases (all hits fell on one contig), the span of the hits ±20 kb was cut out.
  - Each sequence is named `<assembly>_<contig>_<start>_<end>`.
  - With `assembly_source: local` the files get the IDs below, in file-name order. The run writes this
    table to `genome_accessions/local_assemblies.tsv`.

| ID | Assembly | Contig | Cut (1-based) |
|---|---|---|---|
| LOC_000001.1 | GCA_000002655.1 (Af293) | CM000171.1 | 1,351,654-1,698,668 |
| LOC_000002.1 | GCA_028752175.1 | CP084968.1 | 1,257,253-1,603,759 |
| LOC_000003.1 | GCA_028752205.1 | CP084977.1 | 1,253,482-1,600,235 |
| LOC_000004.1 | GCA_040126065.1 (AF100-9B) | CP146362.1 | 2,326,655-2,679,080 |
| LOC_000005.1 | GCA_040142845.1 (ATCC 42202) | CM079236.1 | 3,580,711-3,927,521 |
| LOC_000006.1 | GCA_040142885.1 (ATCC 13073) | CM079229.1 | 2,406,482-2,753,038 |
| LOC_000007.1 | GCA_040142945.1 (B5233) | CM079244.1 | 2,406,484-2,753,048 |
| LOC_000008.1 | GCA_040142975.1 (H237) | CM079250.1 | 1,466,572-1,815,374 |
| LOC_000009.1 | GCA_051225625.1 | CP097565.1 | 1,568,503-1,917,297 |
| LOC_000010.1 | GCA_058970245.1 (eAF1023) | CM179776.1 | 2,294,528-2,640,934 |
| LOC_000011.1 | GCA_058972525.1 (eAF1090) | CM180070.1 | 1,227,827-1,574,208 |

- `example_config.yml`: local reference and local assemblies; InterProScan off.
  - Paths are relative to the repository root.
  - Output goes to `example_output/`, which git ignores.
- `build/make_example.py`: the build script. The accessions, the locus and the window sizes are
  constants at the top.
- `build/expected_sha256.txt`: the sha256 of each file the script writes.
