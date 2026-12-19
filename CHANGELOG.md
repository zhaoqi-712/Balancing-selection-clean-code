# Changelog

All notable changes are listed here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/). Entries marked **changes results** alter the
pipeline's output compared with the version before; each of them was approved before it was made.

## [Unreleased]

### Fixed
- **changes results** InterPro anchor genes: `search_anchor_gene` ordered the reference genes as text, so
  g1000 came before g998, and found the region's gene by substring, so "g12" also matched "g120.t1".
  `count_similar_genes` matched gene names as regular expressions. Genes are now ordered by their
  AUGUSTUS number and matched by their whole name. Results change only for regions whose InterPro window
  crosses a digit boundary (g99/g100, g999/g1000, ...) or whose gene names share a prefix.
- `sequences.extracted_assemblies` removed ".fa" with `str.strip` (which strips characters); now
  `removesuffix`. Assembly and GFF3 files are looked up by their exact accession field.

### Changed
- Code clean-up after the code review (no change in results): ruff configuration and formatting (line
  length 110), checked in CI; every function has a docstring that describes each input (checked by
  `tests/unit/test_docstrings.py`); shared flank checks of the depth and insertion analyses
  (`positions.FlankSettings`, `positions.window_problem`); anchor failures are returned instead of
  written into the settings; faster mean depth per gene with the same output.

### Added
- Insertion analysis (`insertions.enabled`, default false; `insertions.min_length`, `insertions.breakpoint_window`):
  finds loci where some assemblies carry an insertion relative to the reference, which the depth signal
  cannot see. Sites are judged by the number of reference assemblies (one alignment through the site, no
  insertion), within the depth window, so carriers of different insertions count together; then the flank,
  group, sequence, clinker and InterPro steps run as for depth regions. All its outputs go to
  `<base_path>/<species>/insertions/`; the depth results are unchanged.
- User guide, method description and reproduction guide (`docs/user_guide.md`, `docs/method.md`,
  `docs/reproducing.md`); phase 1 code review notes merged into the main line.
- GitHub Actions workflow that runs the unit, legacy and end-to-end tests.
- `CITATION.cff` and this changelog.
- `scripts/run_balsel.sh`: one launcher for any Linux machine or SLURM cluster; activates the named
  environment, checks all tools before the run, and records run time and memory.
- Figures of the method, the pipeline and the grouping rules (`docs/img/`).
- Example data set (`example/`): a 307 kb window of the Af293 reference around MAT1-2 and the matching
  region of 11 assemblies, built from NCBI by `example/build/make_example.py` with checksums; runs in
  about 2 minutes and finds the MAT1-2 region.
- Docker image (`Dockerfile`, published to ghcr.io on release).
- `augustus.workers` (default 1): number of AUGUSTUS runs at the same time on the extracted sequences
  (steps `sequences` and `interpro_sequences`). Does not change results; the end-to-end test checks
  1 and 4 against the thesis code.
- Parameter guide (`docs/parameters.md`): every setting explained, grouped by pipeline stage; linked
  from an Options section in the README.
- Phase 4: configurations and assembly lists for 50 and 100 *A. fumigatus* genomes (near-clones removed),
  and for the other-species test (*N. crassa*, *B. cinerea*, *C. parasitica*).

- New settings, reviewed by Zhaoqi Leng (2026-12-09); their defaults give the thesis results:
  `flanks.min_depth_fraction` and `flanks.depth_rule` (flank depth cutoff and whether one or both sides must
  reach it; before, the cutoff was `depth.lower_fraction`), `flanks.min_group_fraction` (before,
  `min_alignment_fraction` / 3), `augustus.extra_args` and `interpro.extra_args`.
- `flanks.group_by: coverage` with `flanks.group_min_coverage` (0.9): an assembly joins the reference allele
  group when its alignments together cover 90 % of the candidate region, so split alignments count. The
  default `region` keeps the thesis rule (one alignment over the whole region).
- Input switches `reference_source` and `assembly_source` (`ncbi` or `local`). `assembly_source: local` takes
  every FASTA file in `assembly_folder` (IDs `LOC_000001.1`, ... with a table of file names) instead of
  downloading `assembly_list`. Settings of the other source stop the run with a clear message.
- Local reference (`reference_source: local`): `reference_fasta` and `reference_gff` (GFF3) instead of downloading `reference_genome`, and
  `annotation.protein_id_label` for annotations that do not use NCBI's `protein_id`. Existing runs keep
  their download step.
- The run stops with a clear message when `annotation.type_ref` or `annotation.type_augustus` matches no
  GFF feature, or when no RefSeq feature has the `annotation.id_label_ref` attribute.

### Removed
- `annotation.id_label_augustus`: it had no effect (the AUGUSTUS attribute column is used as the ID). A
  config that still sets it is rejected.

### Fixed
- Resume: the `download` fingerprint no longer includes the assembly list path, only its md5, so the same
  list reached through another path does not rerun the whole pipeline. Fingerprints of earlier versions are
  still accepted, so existing runs are not redone.
- Resume: runs made by earlier versions (the phase 3 and 4 runs, and phase 5 before the input switches)
  are no longer redone from `annotate_reference` or `regions` because settings were added since; their
  fingerprints are accepted while the new settings keep their defaults. Checked against fingerprints
  computed with commits 7b418dd and 70ce73b. A run that skips such a step rewrites its state with the current
  fingerprint, so the assembly list path of the earlier versions matters only for the first resume.
- The reference annotation drawn in the clinker plots now uses `annotation.type_ref` and
  `annotation.id_label_ref` instead of a fixed `mRNA` / `locus_tag`, so a local GFF3 works the same way.
  Same output with the defaults.
- `align`: `samtools sort` now writes to a fresh temporary folder and a `.part` file, removes leftovers of
  interrupted runs and checks the BAM with `samtools quickcheck`. Before, leftover temporary files from a
  killed job could make a later sort drop alignments while reporting success.
- Tables list a RefSeq gene once when it has several mRNAs (*B. cinerea*, *N. crassa*); no change for
  *A. fumigatus*.
- The GFF reader warns about missing IDs only for the feature type that is used.
- `scripts/compare_outputs.py` ignores the row order of InterProScan tables and run folder paths.

## [0.3.0] - phase 3 refactor

### Added
- The `balsel` package: one module per pipeline stage, a command line (`balsel run`, `steps`,
  `check-config`), YAML configuration with checked defaults, logging to file, and resume from finished
  steps (`--from-step`, `--to-step`, `--dry-run`, `--force`).
- A list of dropped candidate regions with the reason (`results/dropped_candidate_regions.tsv`).
- Unit tests, regression tests for the thesis code, and an end-to-end test that compares `balsel` with the
  thesis code file by file.

### Changed
- **changes results** (B24 / P2-N1): flank windows are found by gene ID instead of coordinates.
- **changes results** (P2-R4): region gene lists use interval overlap, so RefSeq genes that contain a whole
  region are listed.
- **changes results** (P3-Q3): the flank depth is the mean over the flank genes that exist.
- **changes results** (P3-Q1): InterPro domains are ordered by position and assemblies are sorted, so the
  annotation table no longer depends on InterProScan's output order.

## [0.2.0] - phase 2 test run of the thesis code

### Fixed (in `legacy/`)
- **changes results** (B1): the upstream flank window was one gene off.
- **changes results** (B2): contig names containing `_` were matched wrongly.
- (B10): fixed random seed for the assembly draws.
- (P2-07..09): proteins lost in the InterPro stage.

## [0.1.0] - phase 1 code review

- Review of the thesis code, data flow, parameters and thesis-to-code mapping (`docs/phase1_code_review/`).
