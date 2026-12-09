# Phase 2 bug log

Each entry: **error → cause → change → does it affect results?** Code changes are in `legacy/input_merged_region/`
and listed in `legacy/README.md`. Line numbers refer to the original files (commit `f7ffb5a`).

## Changes made before the first run

### P2-01 · Random sampling is not reproducible (B10)
- **Error**: not a crash. `random.sample()` in `analyze_position.random_select_assembly()` (`:393`) had no seed, so the
  assemblies drawn for clinker plots (7 + 7) and InterPro (≤15 + 15) changed on every run. A baseline could not be reproduced.
- **Cause**: no `random.seed()` anywhere; in addition, the order of the lists being sampled comes from `set()` operations
  (`analyze_position.py:208`, `:552`), whose order depends on Python's string-hash randomisation.
- **Change**: `run_analysis.py` takes `--seed` (default 42) and calls `random.seed()` before the pipeline starts; the
  launcher exports `PYTHONHASHSEED=0`. Commit `65cde0a`.
- **Affects results?** Only which assemblies appear in the clinker plots and the InterPro tables. The candidate gene
  list does not use random sampling. Approved by Zhaoqi Leng (D3).

### P2-02 · Upstream flank window shifted by one gene (B1)
- **Error**: not a crash. For a candidate region whose first gene has index k, `find_position_seq()` returned the
  upstream genes [k-4 … k], i.e. the candidate gene itself as the nearest "upstream" flank, and missed gene k-5.
- **Cause**: `analyze_position.py:243-247` tests `genes[i-1].start <= start <= genes[i].start`. Because `start` equals
  `genes[k].start`, the test is true for both `i = k` and `i = k+1`, and the last match wins (`up_position = k+1`).
- **Change**: strict `<` on the left side, so only `i = k` matches. Commit `57cd255`.
- **Evidence**: `tests/legacy/test_b1_upstream_window.py`. On the original code the test fails with
  `['g6', 'g7', 'g8', 'g9', 'g10']` instead of `['g5', 'g6', 'g7', 'g8', 'g9']` for region g10–g11.
  Thesis p11: "five upstream … genes".
- **Affects results?** Yes. The mean upstream flank depth (filter at `:321-323`) and the farthest upstream anchor change
  by one gene, so the extracted sequences, the 250% distance check and the group counts can change. A second run without
  this fix measures the effect (see README). Approved by Zhaoqi Leng (D4).

### P2-03 · Contig names with "_" are cut, then matched as substrings (B2)
- **Error**: not a crash. For a contig such as `scaffold_1` the pipeline extracted another contig's sequence.
- **Cause**: `analyze_position.py:65-67` keeps only the last `_` field of the read name as the contig name
  (`scaffold_1` → `1`, `NW_012345.1` → `012345.1`), and `make_outputs.py:168` looks it up with `seq in record.id`.
- **Change**: keep the full read name (identical to the record ID in the renamed FASTA), match it exactly, and strip the
  file prefix only when building output file names (`make_outputs.sequence_label()`). Commit `af38dd0`.
- **Evidence**: `tests/legacy/test_b2_contig_names.py`. On the original code, with contigs `scaffold_12` and
  `scaffold_1`, the read names are reduced to `['1', '12']` and extracting `scaffold_1` returns the `scaffold_12` sequence
  (`CCCCCCCCCC` instead of `AAAAAAAAAA`).
- **Affects results?** Only for assemblies whose contig names contain `_`. GenBank (GCA) contig accessions such as
  `CM000169.1` or `JAxxxx010000001.1` have none, so for them the outputs, including file names, are identical.
  Checked for the 10 selected assemblies in the run report. Approved by Zhaoqi Leng (D4).

### P2-07 · Single-line AUGUSTUS proteins absorbed the following comment lines (InterPro stage)
- **Error:** InterProScan stopped with `'sequence' is not an amino acid sequence [MLEN...VA]EVIDENCEFORANDAGAINST...`
  and wrote no result for the whole region (seen in g1534.t1-g1536.t1, 4 occurrences in the baseline run).
- **Cause:** `load_clinker_csv.extract_aminoacid()` handled `# protein sequence = [` only as the start of a
  multi-line block. When the whole protein fits on that line (`[MSTK...]`), the `]` was kept and every following
  `#` comment line ("Evidence for and against this transcript ...") was appended until `end gene`.
  40 gff3 files in the baseline run contain single-line proteins.
- **Change:** if the first line already ends with `]`, take it as the full sequence. Test:
  `tests/legacy/test_p2_protein_extraction.py` (the original code fails it).
- **Affects results?** Only the InterPro annotation table (`interpro_annotation.xlsx`): regions that failed now get
  domains. Candidate regions, depth, grouping and clinker plots are not affected.

### P2-08 · Empty FASTA records for "no_gene" placeholders (InterPro stage)
- **Error:** `'sequence' is not an amino acid sequence []` (16 occurrences); regions g4143.t1-g4145.t1,
  g7316.t1-g7318.t1, g8329.t1 and g8606.t1 got no InterPro result.
- **Cause:** when no gene lies between the flanking reference genes in a divergent allele, `find_intermediate()`
  returns the placeholder `["no_gene"]` (intended). `extract_aminoacid()` still wrote a header with an empty
  sequence, and InterProScan rejects the whole file when one record is empty.
- **Change:** skip records with an empty sequence and print a note. The "no_gene" information itself is kept in the
  annotation table (the assembly is reported as "unpredicted", as before).
- **Affects results?** Only `interpro_annotation.xlsx`, as for P2-07.

### P2-09 · InterProScan started on the output directory; failures and OOM not reported (InterPro stage)
- **Error:** `For the (-i) option you specified a location which is not a file: .../protein_extraction/interpro_annotation`;
  one InterProScan JVM (`-Xmx15G`) was OOM-killed at 01:21:52 (region g5230.t1-g5231.t1 most likely), SLURM state
  OUT_OF_MEMORY, but the pipeline exited 0.
- **Cause:** `interpro_all_sequences()` iterates over `os.listdir(protein_path)`, which includes the
  `interpro_annotation` sub-directory. It runs 4 InterProScan processes in parallel (4 x 15 GB > 48 GB job limit),
  and `interpro_annotation()` ignores the exit status.
- **Change:** take only `*.fasta` files; print a warning on a non-zero exit status; the number of parallel runs is
  read from `BALSEL_INTERPRO_WORKERS` (default 4, unchanged). The InterPro re-run job asks for 80 GB.
- **Affects results?** No for the code change itself; the OOM-killed region gets its annotation in the re-run.

## Environment and helper-script issues (no pipeline code changed)

### P2-04 · AUGUSTUS environment marked for AVX-512 (x86-64-v4)
- **Error**: none at run time; found during setup. The solver added `_x86_64-microarch-level=4` to `balsel-augustus`
  because the login node (Xeon Gold 6130) supports AVX-512, and the `cpu` partition mixes node types.
- **Cause and check**: the SuiteSparse binaries in the environment (`libsuitesparseconfig 7.10.1 h92d6892_7100102`)
  declare `_x86_64-microarch-level >=3`, so they need AVX2 (x86-64-v3), not AVX-512; level 4 was chosen only because the
  host supports it. AUGUSTUS ran on `cpu065` (Xeon Gold 6148). Pinning `_x86_64-microarch-level<=3` alone failed with
  micromamba 2.10.0 (`Error parsing version "1.*^"`, also for `=3` and `=1`), because the host is detected as
  `__archspec=x86_64_v4`.
- **Change**: `envs/augustus.yml` pins `_x86_64-microarch-level<=3`, and `scripts/pegasus/setup_env.sh` exports
  `CONDA_OVERRIDE_ARCHSPEC=x86_64_v3`, which solves (lock: `_x86_64-microarch-level=3=3_x86_64_v3`, same AUGUSTUS 3.5.0
  build). The launcher records the node's CPU model and AVX flags in `run_info.yml`. Compute nodes still need AVX2.
- **Affects results?** No.

### P2-05 · Selection table written with Windows line endings
- **Error**: the last column of `assembly_selection.tsv` read `reason\r` in shell tools.
- **Cause**: `csv.DictWriter` defaults to `\r\n`.
- **Change**: `lineterminator="\n"` in `scripts/select_assemblies.py`.
- **Affects results?** No.

### P2-06 · CheckM and ANI filters never applied
- **Error**: none; `datasets` 18.42.0 returns no `checkm_info` or `average_nucleotide_identity` for any of the 424
  A. fumigatus records, so those two filters in `scripts/select_assemblies.py` did nothing.
- **Change**: the script now warns when a field is missing for every record, and `assembly_selection.md` says so.
- **Affects results?** No change to the selection; the selected assemblies are all chromosome-level or complete.

## New findings (not changed; need Zhaoqi Leng's decision)

### P2-N1 · Downstream window includes the candidate gene when the region ends at the last gene of a sequence
- Mirror image of B1, found while writing the B1 test. When the last candidate gene is the last transcript on its
  sequence, `down_position` is set at `i = m` only (there is no `i = m+1`), so the downstream window is `[m]`, the
  candidate gene itself. This affects only regions at the very end of a chromosome or contig. Not fixed (rule 2).

## Errors during the run

No errors or tracebacks so far (checked at 00:46 EST, job 139006628). Observations:

### P2-R1 · AUGUSTUS runs twice on the whole reference genome (performance only)
- `prepare_alignment.prepare_augustus_reference()` calls `run_augustus_on_fasta()` twice with the same input
  and species, once with `--gff3=off` (GFF/GTF-like output) and once with `--gff3=on` (GFF3 output).
- Each run took about 52 min on 1 core (22:36 → 23:28 → 00:21), about 80% of the wall time up to that point.
- The predictions are the same; only the output format differs. Results are not affected. Candidate for Phase 3:
  run once and convert, or run the two in parallel. Not changed now (rule 2: keep the baseline as the original).

### P2-R2 · Candidate at the start of chromosome 3 dropped (known issue B24)
- Log: `Warning! sequence NC_007196.1,start 400, end 4431 is not found in NC_007196.1 of reference genome.`
- The region starts at or before the first annotated gene of NC_007196.1, so no `i` matches the upstream test,
  `up_position` stays 0 and `find_position_seq()` returns None. The region is skipped, with only this warning.
- This is B24 from the Phase 1 review (`05_issues.md`). Affects results (one candidate region lost in this run),
  so not fixed without Zhaoqi Leng's decision.

### P2-R3 · Result tables written twice
- `results/` and `statistics_data/` hold files with the same names and sizes (xlsx, csv, txt). To be confirmed
  with a checksum after the run; likely a duplicate write, no effect on results.

### P2-R4 · `genomic_region_genes.csv` and `final_candidates.xlsx` list different RefSeq genes
- Example: region g1387.t1 (NC_007194.1:4,615,279-4,616,253) lists AFUA_1G16900 in the XLSX but no RefSeq gene in the
  CSV. Same for g5349.t1, g8329.t1 and AFUA_6G11620 in g7316.t1-g7318.t1.
- Cause: `make_outputs.find_region_gene()` (CSV) keeps a RefSeq gene only when its start **or** end lies inside the
  region, so a gene that fully contains the region is missed (AFUA_1G16900 spans 4,615,099-4,617,349).
  `find_reference_gene()` (XLSX) uses a correct interval overlap, but only for the candidate AUGUSTUS genes, so
  RefSeq genes in the region that do not overlap a candidate gene are left out (e.g. 11 genes of g7127.t1-g7136.t1).
- Affects the gene lists in the output tables (and `all_candidate_genes.txt`, used for GO analysis), not the
  candidate regions. Not changed (rule 2); proposed fix for Phase 3: use one overlap function for both tables.

