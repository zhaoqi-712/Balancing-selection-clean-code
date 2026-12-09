# Phase 4 assembly selection (50 and 100 A. fumigatus genomes)

Generated on Pegasus on 2026-12-08 from the same NCBI metadata as phase 2
(`datasets summary genome taxon "Aspergillus fumigatus" --as-json-lines`, datasets 18.42.0, 424 records):

```bash
python scripts/select_assemblies.py af_report.jsonl --n 49 \
    --exclude-strain Af293 --exclude-accession GCF_000002655.1 --exclude-accession GCA_000002655.1 \
    --exclude-accession GCA_024220425.1 --exclude-accession GCA_000150145.1 \
    --exclude-accession GCA_015572005.1 --exclude-accession GCA_015572025.1 --exclude-accession GCA_015571995.1 \
    --add-accession GCA_000002655.1 \
    --table selection_n50_dedup.tsv --list aspergillus_fumigatus_n50.txt
# same with --n 99 -> selection_n100_dedup.tsv, aspergillus_fumigatus_n100.txt
```

| List | N | md5 |
|---|---:|---|
| `data/accessions/aspergillus_fumigatus_n50.txt` | 50 | `870f7db01516bba244c06546e7002944` |
| `data/accessions/aspergillus_fumigatus_n100.txt` | 100 | `7ec17bb1e254b2c9a2080e63702926d7` |

Both lists end with `GCA_000002655.1` (Af293's GenBank copy, added back as in phase 2). The n50 list is a subset of
the n100 list, and ranks 1–10 are the phase 2 test set.

## Rules

Same ranking as phase 2 (assembly level, then contig N50). Rejected by the script: no strain name (5), NCBI atypical
(3), reference strain (1), duplicate strain (1). NCBI gives no CheckM or ANI fields for any record, so those filters
did nothing.

**Near-clones removed (Zhaoqi Leng, 2026-12-08)**, 5 more accessions excluded, gaps refilled by rank:

- A1160 (GCA_024220425.1) and A1163 (GCA_000150145.1) are derived from CEA10 (kept).
- CAPA A, C, D (GCA_015572005.1, GCA_015572025.1, GCA_015571995.1) are serial isolates from the same patient as
  CAPA B (kept).

No cap per BioProject (Zhaoqi Leng's choice). In the n100 list PRJNA833221 has 40 assemblies, PRJNA1482980 18 and
PRJNA787571 11, so population structure is checked after the `tables` step before the later steps run.

Beyond rank 99 only about 25 Scaffold-level assemblies (contig N50 ≤ 216 kb) and 284 Contig-level assemblies are left,
so N = 100 is about the limit before assemblies get clearly more fragmented.

## Candidates

Ranks are from the selection before the near-clones were removed. Rows marked "—" were added after the removal.

| Rank (original) | Accession | Strain | Level | Mb | Contigs | Contig N50 (kb) | BioProject | In list |
|---:|---|---|---|---:|---:|---:|---|---|
| 1 | GCA_028752205.1 | Afir964 | Complete | 28.52 | 8 | 3954 | PRJNA768288 | n50, n100 |
| 2 | GCA_028752175.1 | Afir974 | Complete | 28.63 | 8 | 3924 | PRJNA768288 | n50, n100 |
| 3 | GCA_051225625.1 | CEA10 | Complete | 29.32 | 8 | 3901 | PRJNA838920 | n50, n100 |
| 4 | GCA_040126065.1 | AF100-9B | Complete | 28.30 | 8 | 3760 | PRJNA1078832 | n50, n100 |
| 5 | GCA_058970245.1 | eAF1023 | Complete | 27.75 | 8 | 3759 | PRJNA1399635 | n50, n100 |
| 6 | GCA_040142845.1 | ATCC 42202 | Chr | 28.89 | 15 | 4706 | PRJNA1078816 | n50, n100 |
| 7 | GCA_040142945.1 | B5233 | Chr | 28.84 | 13 | 3948 | PRJNA1078823 | n50, n100 |
| 8 | GCA_040142885.1 | ATCC 13073 | Chr | 28.63 | 9 | 3906 | PRJNA1078813 | n50, n100 |
| 9 | GCA_058972525.1 | eAF1090 | Chr | 28.30 | 12 | 3891 | PRJNA1399639 | n50, n100 |
| 10 | GCA_040142975.1 | H237 | Chr | 29.20 | 23 | 3847 | PRJNA1078831 | n50, n100 |
| 11 | GCA_058972625.1 | eAF1436 | Chr | 28.22 | 10 | 3827 | PRJNA1399637 | n50, n100 |
| 12 | GCA_040167795.1 | W72310 | Chr | 28.15 | 10 | 3808 | PRJNA614926 | n50, n100 |
| 13 | GCA_024220425.1 | A1160 | Chr | 29.26 | 10 | 3800 | PRJNA838920 | removed (near-clone) |
| 14 | GCA_040142855.1 | 47-10 | Chr | 29.16 | 12 | 3780 | PRJNA1078800 | n50, n100 |
| 15 | GCA_040142875.1 | 08-19-02-30 | Chr | 29.06 | 16 | 3646 | PRJNA1078798 | n50, n100 |
| 16 | GCA_040142865.1 | 47-4 | Chr | 29.10 | 26 | 2638 | PRJNA1078810 | n50, n100 |
| 17 | GCA_040167805.1 | D141 | Chr | 28.70 | 28 | 2017 | PRJNA1078828 | n50, n100 |
| 18 | GCA_040142955.1 | ATCC 46645 | Chr | 30.53 | 20 | 1960 | PRJNA1078818 | n50, n100 |
| 19 | GCA_025118165.1 | IP_24 | Scf | 28.60 | 374 | 740 | PRJNA825395 | n50, n100 |
| 20 | GCA_023620925.1 | M1650 | Scf | 28.60 | 113 | 668 | PRJNA833221 | n50, n100 |
| 21 | GCA_001599455.1 | JCM 10253 | Scf | 28.39 | 112 | 624 | PRJDB3633 | n50, n100 |
| 22 | GCA_023620985.1 | PG3602 | Scf | 28.60 | 121 | 615 | PRJNA833221 | n50, n100 |
| 23 | GCA_023620295.1 | PF3501 | Scf | 28.59 | 130 | 610 | PRJNA833221 | n50, n100 |
| 24 | GCA_023620225.1 | PB4204 | Scf | 28.84 | 167 | 603 | PRJNA833221 | n50, n100 |
| 25 | GCA_029618195.1 | 5.1TA | Scf | 28.30 | 206 | 602 | PRJNA787571 | n50, n100 |
| 26 | GCA_029618285.1 | 0040679185 AFU 30/06 | Scf | 29.05 | 620 | 590 | PRJNA787571 | n50, n100 |
| 27 | GCA_023620135.1 | PB4306 | Scf | 28.83 | 168 | 589 | PRJNA833221 | n50, n100 |
| 28 | GCA_023620175.1 | Y1703 | Scf | 28.60 | 109 | 579 | PRJNA833221 | n50, n100 |
| 29 | GCA_025201645.1 | IP_23 | Scf | 28.51 | 318 | 562 | PRJNA825394 | n50, n100 |
| 30 | GCA_001715275.2 | LMB-35Aa | Scf | 27.52 | 264 | 557 | PRJNA298653 | n50, n100 |
| 31 | GCA_025765995.1 | R4506 | Scf | 28.80 | 180 | 549 | PRJNA833221 | n50, n100 |
| 32 | GCA_023620105.1 | R2806 | Scf | 28.58 | 172 | 543 | PRJNA833221 | n50, n100 |
| 33 | GCA_029618165.1 | M.20.0011028 | Scf | 28.63 | 297 | 540 | PRJNA787571 | n50, n100 |
| 34 | GCA_023620865.1 | PB30-11 | Scf | 28.56 | 201 | 539 | PRJNA833221 | n50, n100 |
| 35 | GCA_029618205.1 | 070 01-70-BAL-1 | Scf | 28.63 | 239 | 539 | PRJNA787571 | n50, n100 |
| 36 | GCA_023621025.1 | F2701 | Scf | 28.57 | 157 | 531 | PRJNA833221 | n50, n100 |
| 37 | GCA_023620085.1 | R2404 | Scf | 29.16 | 141 | 531 | PRJNA833221 | n50, n100 |
| 38 | GCA_023620875.1 | PT4105 | Scf | 28.59 | 133 | 530 | PRJNA833221 | n50, n100 |
| 39 | GCA_023620795.1 | PM1906 | Scf | 28.60 | 131 | 527 | PRJNA833221 | n50, n100 |
| 40 | GCA_023620195.1 | PF1904 | Scf | 28.59 | 145 | 526 | PRJNA833221 | n50, n100 |
| 41 | GCA_023620325.1 | PH4002 | Scf | 28.34 | 208 | 522 | PRJNA833221 | n50, n100 |
| 42 | GCA_023621065.1 | PM1903 | Scf | 28.59 | 129 | 519 | PRJNA833221 | n50, n100 |
| 43 | GCA_029618175.1 | M.20.0011027 | Scf | 28.63 | 348 | 517 | PRJNA787571 | n50, n100 |
| 44 | GCA_060370595.1 | 64 | Scf | 28.01 | 324 | 514 | PRJNA1482980 | n50, n100 |
| 45 | GCA_023620275.1 | S3811D | Scf | 28.59 | 133 | 511 | PRJNA833221 | n50, n100 |
| 46 | GCA_029618185.1 | 0030661546 AFU 25/06 | Scf | 29.53 | 469 | 511 | PRJNA787571 | n50, n100 |
| 47 | GCA_023620155.1 | R2805 | Scf | 28.60 | 109 | 507 | PRJNA833221 | n50, n100 |
| 48 | GCA_023620935.1 | PH1799 | Scf | 28.59 | 119 | 500 | PRJNA833221 | n50, n100 |
| 49 | GCA_029618255.1 | 0040668669 AFU 30/06 | Scf | 27.69 | 288 | 500 | PRJNA787571 | n50, n100 |
| 50 | GCA_060371155.1 | 338 | Scf | 28.22 | 351 | 487 | PRJNA1482980 | n50, n100 |
| 51 | GCA_023620375.1 | F1903 | Scf | 28.60 | 121 | 486 | PRJNA833221 | n100 |
| 52 | GCA_023621035.1 | PA1607 | Scf | 29.25 | 232 | 477 | PRJNA833221 | n100 |
| 53 | GCA_029618275.1 | 0040675686 AFU 30/06 | Scf | 27.92 | 447 | 470 | PRJNA787571 | n100 |
| 54 | GCA_023620895.1 | PB4205 | Scf | 28.82 | 188 | 468 | PRJNA833221 | n100 |
| 55 | GCA_023620335.1 | M40-03A | Scf | 28.61 | 142 | 465 | PRJNA833221 | n100 |
| 56 | GCA_025766145.1 | B3604 | Scf | 28.68 | 323 | 463 | PRJNA833221 | n100 |
| 57 | GCA_023620055.1 | R1620 | Scf | 29.27 | 213 | 460 | PRJNA833221 | n100 |
| 58 | GCA_023620995.1 | Y3805 | Scf | 28.60 | 121 | 459 | PRJNA833221 | n100 |
| 59 | GCA_025766085.1 | F1804 | Scf | 29.23 | 210 | 452 | PRJNA833221 | n100 |
| 60 | GCA_023620255.1 | R1907 | Scf | 28.51 | 274 | 443 | PRJNA833221 | n100 |
| 61 | GCA_060371735.1 | 102 | Scf | 27.82 | 355 | 434 | PRJNA1482980 | n100 |
| 62 | GCA_060371695.1 | 101 | Scf | 28.22 | 377 | 431 | PRJNA1482980 | n100 |
| 63 | GCA_025766105.1 | S3901 | Scf | 28.81 | 187 | 430 | PRJNA833221 | n100 |
| 64 | GCA_029618335.1 | 0040676907 AFU 25/06 | Scf | 29.71 | 608 | 429 | PRJNA787571 | n100 |
| 65 | GCA_023620605.1 | X1902 | Scf | 28.54 | 154 | 428 | PRJNA833221 | n100 |
| 66 | GCA_023620165.1 | PM4304 | Scf | 28.72 | 313 | 428 | PRJNA833221 | n100 |
| 67 | GCA_029618305.1 | 0040676010 AFU 30/06 | Scf | 28.40 | 234 | 428 | PRJNA787571 | n100 |
| 68 | GCA_060370645.1 | 62 | Scf | 28.06 | 350 | 426 | PRJNA1482980 | n100 |
| 69 | GCA_051942955.1 | F2 | Scf | 28.58 | 237 | 422 | PRJNA1280271 | n100 |
| 70 | GCA_023621075.1 | PT4101 | Scf | 28.57 | 220 | 418 | PRJNA833221 | n100 |
| 71 | GCA_029618225.1 | 0040673067 AFU 30/06 | Scf | 28.53 | 353 | 414 | PRJNA787571 | n100 |
| 72 | GCA_060371495.1 | 164 | Scf | 27.76 | 360 | 411 | PRJNA1482980 | n100 |
| 73 | GCA_060371235.1 | 335 | Scf | 27.88 | 256 | 410 | PRJNA1482980 | n100 |
| 74 | GCA_023620755.1 | R4201 | Scf | 28.57 | 190 | 409 | PRJNA833221 | n100 |
| 75 | GCA_015586125.1 | IF1SW-F4 | Scf | 28.15 | 186 | 400 | PRJNA659567 | n100 |
| 76 | GCA_023620835.1 | PK1002 | Scf | 28.58 | 155 | 399 | PRJNA833221 | n100 |
| 77 | GCA_023620825.1 | PF1804 | Scf | 28.86 | 269 | 393 | PRJNA833221 | n100 |
| 78 | GCA_000150145.1 | A1163 | Scf | 29.21 | 223 | 391 | PRJNA18733 | removed (near-clone) |
| 79 | GCA_023620975.1 | PA4301 | Scf | 28.76 | 345 | 390 | PRJNA833221 | n100 |
| 80 | GCA_060370835.1 | 56 | Scf | 28.12 | 436 | 387 | PRJNA1482980 | n100 |
| 81 | GCA_060371115.1 | 344 | Scf | 28.54 | 477 | 383 | PRJNA1482980 | n100 |
| 82 | GCA_060370775.1 | 58 | Scf | 28.26 | 442 | 367 | PRJNA1482980 | n100 |
| 83 | GCA_060370895.1 | 40 | Scf | 27.74 | 405 | 362 | PRJNA1482980 | n100 |
| 84 | GCA_060370275.1 | R57 | Scf | 28.01 | 283 | 352 | PRJNA1482980 | n100 |
| 85 | GCA_015572015.1 | CAPA B | Scf | 28.63 | 463 | 335 | PRJNA673120 | n100 |
| 86 | GCA_060370295.1 | A5 | Scf | 28.84 | 418 | 318 | PRJNA1482980 | n100 |
| 87 | GCA_023620365.1 | PM1702 | Scf | 28.49 | 363 | 312 | PRJNA833221 | n100 |
| 88 | GCA_023620235.1 | PT4102 | Scf | 28.54 | 226 | 311 | PRJNA833221 | n100 |
| 89 | GCA_015572025.1 | CAPA C | Scf | 28.19 | 322 | 303 | PRJNA673120 | removed (near-clone) |
| 90 | GCA_015572005.1 | CAPA A | Scf | 29.05 | 406 | 301 | PRJNA673120 | removed (near-clone) |
| 91 | GCA_060370565.1 | 66 | Scf | 28.08 | 466 | 298 | PRJNA1482980 | n100 |
| 92 | GCA_060370635.1 | 63 | Scf | 27.96 | 364 | 297 | PRJNA1482980 | n100 |
| 93 | GCA_060371045.1 | 346 | Scf | 27.95 | 593 | 281 | PRJNA1482980 | n100 |
| 94 | GCA_023620045.1 | PT30-03 | Scf | 28.67 | 218 | 279 | PRJNA833221 | n100 |
| 95 | GCA_060370285.1 | R59 | Scf | 28.09 | 304 | 272 | PRJNA1482980 | n100 |
| 96 | GCA_060370395.1 | A3 | Scf | 28.15 | 288 | 264 | PRJNA1482980 | n100 |
| 97 | GCA_020499675.1 | NRZ-2016-141 | Scf | 28.79 | 503 | 234 | PRJNA697844 | n100 |
| 98 | GCA_020500455.1 | NRZ-2017-101 | Scf | 28.96 | 599 | 223 | PRJNA697844 | n100 |
| 99 | GCA_015571995.1 | CAPA D | Scf | 28.37 | 494 | 221 | PRJNA673120 | removed (near-clone) |
| — | GCA_060227485.1 | GXZY910 | Scf | 28.05 | 394 | 216 | PRJNA1399093 | n100 |
| — | GCA_020500655.1 | NRZ-2017-322 | Scf | 28.77 | 497 | 211 | PRJNA697844 | n100 |
| — | GCA_020500645.1 | NRZ-2017-346 | Scf | 28.78 | 474 | 211 | PRJNA697844 | n100 |
| — | GCA_025766045.1 | PYS2101 | Scf | 28.63 | 275 | 207 | PRJNA833221 | n100 |
| — | GCA_018804105.1 | ICMP 23421 | Scf | 28.97 | 330 | 189 | PRJNA726267 | n100 |
