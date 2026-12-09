# Other-species test (before phase 4)

Goal: check that balsel runs on species other than *A. fumigatus* (RefSeq GFF
differences, assembly quality, AUGUSTUS models) and whether known
heterokaryon-incompatibility (het/vic) loci are among the candidates.
Requested by Zhaoqi Leng on 2026-12-07 with a table of known het genes; species and
assemblies approved by Zhaoqi Leng on 2026-12-08.

## Species survey (NCBI, 2026-12-07)

| species | GenBank assemblies | RefSeq reference | AUGUSTUS model | used |
|---|---|---|---|---|
| *Neurospora crassa* | 9 | GCF_000182925.2 (OR74A, chromosome) | neurospora_crassa | yes, all |
| *Botrytis cinerea* | 66 | GCF_000143535.2 (B05.10, complete) | botrytis_cinerea | yes, 21 |
| *Cryphonectria parasitica* | 98 | GCF_011745365.1 (EP155) | none; magnaporthe_grisea borrowed | yes, 21 |
| *Podospora anserina* | 4 | GCF_000226545.1 (S mat+) | none | no, too few assemblies |
| *Coprinopsis cinerea* | 3 | GCF_000182895.1 (okayama7#130) | coprinus_cinereus | no, too few assemblies |

All five RefSeq GFFs are standard NCBI GFF3: mRNA features exist and gene and
mRNA lines carry `locus_tag`, so the default `annotation` settings apply.
Differences found:

- Several mRNAs per gene (same `locus_tag`): *B. cinerea* 1476 genes,
  *N. crassa* 898, *C. cinerea* 1, *A. fumigatus* 0. Flank windows and
  candidate genes use the AUGUSTUS annotation (one transcript per gene), but
  the RefSeq gene lists in the result tables listed such genes once per
  transcript. Fixed in c4e0ccd (each gene listed once; no change for
  *A. fumigatus*).
- Many `partial=true` genes in *P. anserina*, *C. cinerea* and
  *C. parasitica* (not used by the pipeline).

## Assembly selection

Each list contains the GenBank copy of the reference (as in the
*A. fumigatus* runs) plus the selected assemblies. Other assemblies were ranked
by contig N50, one per strain, total length within 38-48 Mb (*B. cinerea*) or
±15 % of the reference (*C. parasitica*).

- `data/accessions/neurospora_crassa_test.txt` (N = 9): all available,
  including four fragmented INRA 2023 assemblies (7500-9900 contigs, contig
  N50 about 75 kb).
- `data/accessions/botrytis_cinerea_test.txt` (N = 21): 8 assemblies with
  contig N50 about 2.5 Mb (including the complete Vv3 and Sl3 genomes), 12 with
  160-360 kb. Includes T4 (GCA_000292645.1), the source of the Bcvic sequences.
- `data/accessions/cryphonectria_parasitica_test.txt` (N = 21): 7 with contig
  N50 2.7-5.4 Mb (including the chromosome-level ES15), 13 WSL 2020 assemblies
  with 150-250 kb.

## Known loci (positive controls)

Located in the reference annotation by ID, or with diamond blastp
(`--ultra-sensitive`) of the published proteins against the reference proteome.

*N. crassa* (by ID):

| locus | genes | location |
|---|---|---|
| plp-1 / sec-9 | NCU09244, NCU09245, NCU09243 | NC_026501.1, ~9.43 Mb |
| cwr | NCU01380, NCU01382 | NC_026505.1, ~3.84 Mb |
| doc | NCU07191, NCU07192 | NC_026505.1, ~6.28 Mb |
| tol | NCU04453 | NC_026504.1 |
| het-c / pin-c | NCU03493, NCU03494 | NC_026502.1, ~0.49 Mb |
| un-24 / het-6 | NCU03539, NCU03533 | NC_026502.1, 0.32-0.34 Mb |
| rcd-1 | NCU05712 | NC_026503.1 |
| mat A-1 | NCU01958 | |

*B. cinerea* (diamond, T4 proteins):

| locus | gene | location | identity |
|---|---|---|---|
| Bcvic (CCD56432.1) | BCIN_01g01220 | NC_037310.1:489323-493762 | 69.8 % |
| neighbour (CCD56430.1) | BCIN_01g01210 | NC_037310.1:486520-488091 | 91.2 % |

*C. parasitica* (diamond):

| locus | gene(s) | location | note |
|---|---|---|---|
| vic2 / vic2a | M406DRAFT_352811, M406DRAFT_103194 | NW_024468915.1:1.66-1.67 Mb | 96.5 % / 100 % |
| vic4 | M406DRAFT_255909 | NW_024468912.1:1076299-1077428 | 100 %; the other allele is a different protein |
| vic6 / pix6 | M406DRAFT_231803, M406DRAFT_252363 | NW_024468911.1:4.886-4.890 Mb | 94.6 % / 100 % |
| vic1a / vic1b | M406DRAFT_258862, M406DRAFT_356517 | NW_024468913.1:0.92 Mb | EP155 gene models truncated (qcov 19-56 %) |
| vic1c, vic1d, vic3a, vic3b | not found | | no complete gene in the EP155 annotation |

## Runs

Jobs 139022993 (*N. crassa*), 139022994 (*B. cinerea*), 139022995
(*C. parasitica*), commit 2f4d301, 8 CPUs each.

| species | result | kept / dropped regions | known loci |
|---|---|---|---|
| *C. parasitica* (N = 21) | all 11 steps, 2:39:30, peak 25.9 GB | 37 / 34 | vic4, vic6/pix6, vic1a/1b inside kept regions; vic2 not a candidate (depth 18-21 of 21, no intermediate-depth bases) |
| *B. cinerea* (N = 21) | stopped by Zhaoqi Leng after clinker_plots (3:19:19) | 121 / 48 | Bcvic (BCIN_01g01220 = g100.t1) was a depth candidate but dropped as "small allele group" (ref group 2 assemblies, minimum 2.1) |
| *N. crassa* (N = 9) | stopped after tables (Zhaoqi Leng's choice: 724 regions would exceed 24 h) | 724 / 27 | 6 of 9 loci inside kept regions, but not informative (see below) |

*N. crassa*: in 655 of the 724 kept regions (90 %) the divergent group is a
subset of five assemblies, FGSC 4830 and the four INRA 2023 assemblies (459
regions: exactly these five). These five are 37-38 Mb long against 40-42 Mb
for the others, which points to a deeply diverged lineage (or a
misidentified species) rather than to assembly fragmentation (FGSC 4830 has
93 contigs). Lesson for phase 4: check population structure / species
assignment of the assemblies, not only assembly quality.

Compatibility: all three RefSeq GFFs worked with the default settings. Fixes
from this test: several mRNAs per gene (c4e0ccd), warning about missing IDs
only for the selected feature type (f68ba0a).

*C. parasitica* also has a kept region (g5159-g5160) containing
M406DRAFT_290452, the best reference hit of the other vic4 allele
(AET07147.1, 25.6 % identity), 2.2 Mb from vic4 on the same scaffold.

## Speed-up attempt (not used)

A speed-up (parallel AUGUSTUS and clinker, prefix-sum depth) is on branch
`phase4-speedup` with its checks in `docs/phase4_speedup/README.md`. It gave
identical results on *A. fumigatus* but only about 20-35 % less run time, and
Zhaoqi Leng decided on 2026-12-08 to keep the simpler code. Two fixes found during
that work were kept: `samtools sort` with a fresh temporary folder, removal of
leftovers of interrupted runs and `samtools quickcheck` (an interrupted sort
had made a later run lose 2 BAM records while reporting success), and
`scripts/compare_outputs.py` improvements.

## Rerun with the phase 6 version

Both species were run again with all 11 steps, commit 1cc9903, through `scripts/run_balsel.sh` on 8 CPUs
and 80 GB (SLURM jobs 139035251 and 139035252). *C. parasitica* used the local input settings: the
reference FASTA and GFF3 from the earlier download (`reference_source: local`) and a folder with the 21
assembly FASTA files (`assembly_source: local`).

| | *B. cinerea* (NCBI download) | *C. parasitica* (local files) |
|---|---|---|
| wall time | 6 h 40 min | 2 h 50 min |
| peak memory (sacct, incl. InterProScan) | 28.0 GB | 25.9 GB |
| disk | 6.1 GB | 3.6 GB |
| candidate genes / merged regions / kept | 270 / 169 / 121 (same as before) | 131 / 72 / 36 (before: 124 / 71 / 37) |

*B. cinerea*: gene depths, candidate gene lists and region tables are identical (md5) to the earlier run,
and so are the dropped regions and their reasons. The earlier run had stopped after the clinker plots; this
one also has the InterPro annotation.

*C. parasitica*: the reference files are identical, and with the ID table
(`genome_accessions/local_assemblies.tsv`) the 21 local assemblies are the 21 earlier ones. The primary
alignments in the BAM are identical. The difference is in the alignments that have several equally good
places (MAPQ 0, 368 and 370 reads): minimap2 picks one of them depending on the sequence names, and local
inputs rename the contigs (`LOC_000001.1_...` instead of `GCA_..._...`). This changed the mean depth of 66
genes slightly. One region near the thresholds, g4509-g4510 (NW_024468912.1:556504-564653, two
uncharacterized proteins, not a known vic/pix locus), dropped from 5.6/7.2 to 4.7/4.3 mean depth and was
then dropped as a small allele group (reference 2, divergent 13). The other 36 regions are the same. This is
the MAPQ question in [method.md, section 7](../method.md#7-open-questions): a minimum MAPQ for depth would
remove this sensitivity to sequence names.
