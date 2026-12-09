# Phase 4: 50 and 100 *A. fumigatus* genomes

Goal: run `balsel` on larger genome sets and check that the known loci are still found. Assembly selection
(near-clones removed, approved by Zhaoqi Leng on 2026-12-08): [assembly_selection.md](assembly_selection.md).

## Runs

Commit `7b418dd` (no pipeline changes since `22e2f47`), configs `config/aspergillus_fumigatus_n50.yml` and
`_n100.yml`, 8 CPUs and 80 GB per job on Pegasus. Each N ran in two jobs: steps 1-6 with `--to-step tables`
(to check the candidate regions first), then steps 7-11 resumed from there.

| | N = 50 | N = 100 |
|---|---|---|
| jobs | 139031638, 139032624 | 139031639, 139032625 |
| wall time, steps 1-6 / 7-11 | 57:46 / 1:58:04 | 1:04:26 / 1:40:24 |
| peak memory (sacct, incl. InterProScan JVMs) | 22.6 GB | 25.2 GB |
| disk | 4.7 GB | 6.5 GB |
| intermediate depth window | 10-40 | 20-80 |
| candidate genes / merged regions | 137 / 40 | 140 / 42 |
| kept / dropped regions | 26 / 14 | 24 / 18 |
| final candidate table rows | 75 | 66 |
| InterPro annotation rows (regions) | 102 (25) | 85 (23) |

Seconds per step (N = 50 / N = 100): download 74 / 143, align 294 / 589, annotate_reference 2766 / 2755,
depth 249 / 258, regions 48 / 86, tables 15 / 15, sequences 1466 / 1094, clinker_plots 698 / 639,
interpro_sequences 1801 / 1332, clinker_data 2165 / 2416, interpro 942 / 532.

Only `align` grows with N. The steps after `tables` depend on the number of kept regions, because the
number of assemblies drawn per group is fixed (7 for plots, 15 for InterPro). The two jobs ran on different
nodes, which explains why N = 100 was not slower.

Dropped regions: N = 50 flank depth 5, empty allele group 4, small allele group 3, at sequence end 2;
N = 100 flank depth 6, empty allele group 5, small allele group 5, at sequence end 1, too few assemblies 1.

Log: no errors. One known warning ("g5296.t1 did not find reference gene in clinker data"), also seen in
phase 3, so region g5296 (AFUA_5G00400/00410) is in the candidate table but has no InterPro rows.
InterProScan reported "Lookup version check failed" and "Network is unreachable" (the compute nodes cannot
reach the EBI lookup service, so everything is computed locally), and clinker reported "Could not find
parent gene" for GFF features without a parent (informational).

## Known loci

All six known loci are kept at N = 11, 50 and 100, and their two allele groups carry different domains:

| locus | reference genes | InterPro: divergent group | InterPro: reference group |
|---|---|---|---|
| hetA | AFUA_2G17420 | nucleoside phosphorylase + NB-ARC | nucleoside phosphorylase only |
| hetB | AFUA_5G01005 | CHAT domain | no domain |
| hetC | AFUA_6G13820 | patatin-like phospholipase | no domain |
| hetD | AFUA_8G01480-01500 | potassium channel; 10 of 15 also nucleoside phosphorylase | potassium channel |
| hetE | AFUA_6G07010-07030 | Zn(2)Cys(6) / fungal transcription factor, SAM, PH | the same plus a nephrocystin 3 N-terminal domain |
| MAT1-2-4, MAT1-2 | AFUA_3G06160/06170 | MAT alpha 1 HMG-box (MAT1-1 idiomorph) | HMG box (MAT1-2) |

## Overlap between N

Kept regions shared: N = 11 and N = 50, 19; N = 11 and N = 100, 17; N = 50 and N = 100, 23.

- Kept at N = 50 but not at N = 100: g4023 (AFUA_3G13730; at N = 100 the divergent group has 6 assemblies,
  below the minimum of 10), g7127-g7135 (20 genes from AFUA_6G09300; at N = 100 only g7129-g7130 is a
  candidate, with an empty divergent group) and g8329 (AFUA_8G02250).
- New at N = 100: g4818-g4819 (AFUA_4G09390, AFUA_4G09400; NC_007197.1:2454086-2458918).

## Checks of the assembly set

Share of the reference covered by each assembly's alignments: N = 50 91.7-98.0 % (median 93.3 %); N = 100
median 93.2 %, lowest 91.4 %, except one assembly:

- **GCA_051942955.1 (strain F2, PRJNA1280271)** covers 0.02 % of the reference. Its assembly name
  ("DHU_Fsp_f2_v1") and GC content (47.3 % against about 49.2 %) suggest a mislabelled *Fusarium*. NCBI
  reports no ANI check for these records, so the selection script could not catch it. Zhaoqi Leng decided to keep
  it (one assembly has little effect; it only raises N by one). A coverage or ANI check before a run is
  listed in [method.md](../method.md#6-known-limitations).

No sign of population structure driving the results (24-26 regions, against 724 in *N. crassa*), even though
three BioProjects contribute 68 of the 100 assemblies.

## Allele groups in long regions

Regions with very unequal groups (for example g3223-g3232 at N = 100: reference group 1, divergent 80) were
dropped as "small allele group". They pass the depth step because depth counts every aligned base, while the
reference group needs one alignment over the whole region; in a long merged region (here 54 kb, 10 genes)
almost no assembly has one. The same effect is visible, less extreme, in kept regions: g3127-g3137 at
N = 100 (48.7 kb, reference group 15 after the flank checks) and g7127-g7135 at N = 50 (74 kb, reference
group 5, just at the minimum). Zhaoqi Leng decided to keep the grouping rule unchanged as the default and to add
`flanks.group_by: coverage` as an option (phase 5); the comparison is below.

## Grouping rule: `region` against `coverage` (phase 5)

Commit `299169a`, configs as above plus `flanks: {group_by: coverage, group_min_coverage: 0.9}`, steps
`regions` and `tables` rerun on copies of the phase 4 runs (SLURM jobs 139035081 and 139035082, about 6 min
each). The recomputed depth tables and filtered GFFs were identical (md5) to phase 4.

| | kept, `region` | kept, `coverage` | gained | lost |
|---|---:|---:|---:|---:|
| N = 50 | 26 | 22 | 2 | 6 |
| N = 100 | 24 | 19 | 3 | 8 |

Reference / divergent group sizes, `region` → `coverage`:

- **Gained** (long regions whose reference group was undercounted): N = 100 g2827 (1/50 → 17/34),
  g3223-g3232 (1/80 → 46/35), g4217-g4219 (1/71 → 46/26); N = 50 g3230-g3232 (1/39 → 26/14),
  g4217-g4219 (1/43 → 25/19).
- **Lost** at N = 100: the divergent group became empty or 1 in g4143-g4145 (28/71 → 99/0), g4204
  (70/23 → 93/0), g5299-g5302 (79/20 → 99/0), g5778-g5779 (27/69 → 96/0), g8088 (24/64 → 88/0) and g5383
  (32/34 → 65/1); too small in g3127-g3137 (15/20 → 29/6) and g5230-g5231 (18/17 → 28/7). At N = 50 the
  same kind of regions were lost (g4143-g4145, g4204, g5300, g5383, g5778-g5779, g8088).
- **Swapped**: g1913 (N = 100 16/80 → 72/24; N = 50 11/38 → 39/10) and g3123-g3137 at N = 50 (8/19 → 19/8).
- g7127-g7135 (N = 50, 74 kb) is unchanged (5/23).
- **Known loci**: all kept under both rules; hetA, hetB, hetC, hetE and MAT1-2 have identical groups, hetD
  changes slightly (N = 100 55/39 → 58/36; N = 50 24/24 → 27/21).

Why regions are lost: `coverage` measures coverage over the whole merged region. When the divergent part is a
short insertion or deletion (a few hundred bp in a region of several kb, e.g. g4204, 8.9 kb), an assembly
that lacks it still covers more than 90 % of the region and counts as reference, so the divergent group
empties. `coverage` with 0.9 therefore suits long regions split by breakpoints but hides short
presence/absence differences. Measuring coverage only over the candidate genes, or over the
intermediate-depth bases, would avoid both effects; this is not implemented. Per-region tables:
`phase5_grouping/compare_n50.tsv` and `compare_n100.tsv` on Pegasus.
