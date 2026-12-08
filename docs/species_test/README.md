# Other-species test (before phase 4)

Goal: check that balsel runs on species other than *A. fumigatus* (RefSeq GFF
differences, assembly quality, AUGUSTUS models) and whether known
heterokaryon-incompatibility (het/vic) loci are among the candidates.
Requested by Eric on 2026-12-07 with a table of known het genes; species and
assemblies approved by Eric on 2026-12-08.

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

(to be filled in)
