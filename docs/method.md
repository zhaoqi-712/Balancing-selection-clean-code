# Method

This page describes what `balsel` computes, with the exact rules and thresholds of the code. The idea and
the evaluation are from the MSc thesis (Leng 2026); a longer plain-language explanation with references to
the thesis pages is in [phase1_code_review/06_method_explained.md](phase1_code_review/06_method_explained.md).

## 1. Idea

Long-term balancing selection keeps two or more allele types at a locus for so long that their sequences
diverge beyond alignment (idiomorphs), as at fungal mating-type and heterokaryon-incompatibility (*het*)
loci. SNP-based scans cannot see such loci, because the alternative alleles do not align.

`balsel` uses exactly that. It aligns the assemblies of many strains of one species to a reference genome
and counts, for every reference base, how many assemblies align there (the depth). At an idiomorph locus,
strains with the reference allele align and strains with another allele do not, so the depth is
intermediate, while the conserved genes around the locus are aligned in all strains.

The target signature is: **conserved flanks, a middle part present in some strains and absent or
unalignable in others, and neither allele group rare.**

<p align="center">
  <img src="img/concept.svg" width="860" alt="Reference genes with k flank genes on each side of a candidate region; the reference allele group aligns over the region, the divergent allele group only at the flanks; depth drops to between lo·N and hi·N over the region.">
</p>

## 2. Notation

The rules below use letters for the values you can set, so that a number in the text never looks like a
fixed part of the method. The defaults are the settings of the thesis.

| symbol | meaning | setting | default |
|---|---|---|---|
| *N* | number of assemblies in the list (the reference's own GenBank copy counts if it is in the list) | lines of `assembly_list` | – |
| *lo*, *hi* | lower and upper end of the intermediate depth window, as fractions of N | `depth.lower_fraction`, `depth.upper_fraction` | 0.2, 0.8 |
| *k* | flank genes on each side of a region | `flanks.upstream_genes`, `flanks.downstream_genes` | 5, 5 |
| *f* | minimum mean flank depth, as a fraction of N | `flanks.min_depth_fraction` | 0.2 |
| *r* | minimum aligned length of one alignment, as a fraction of the interval it covers | `flanks.min_read_length_fraction` | 0.9 |
| *c* | minimum combined coverage for the reference group with `group_by: coverage` | `flanks.group_min_coverage` | 0.9 |
| *a* | minimum number of assemblies with usable anchors, as a fraction of N | `flanks.min_alignment_fraction` | 0.3 |
| *g* | minimum size of each allele group, as a fraction of N | `flanks.min_group_fraction` | 0.1 |
| *e* | sequence added on each side of the anchors when a region is extracted | `extraction.extend` | 5000 bp |
| *m* | assemblies drawn per allele group for the clinker plots | `extraction.assemblies_visualization` | 7 |
| *s* | assemblies drawn per allele group for the InterPro analysis | `extraction.assemblies_interpro` | 15 |

Other values are named by their setting, followed by its default. Why each default was chosen, and
what happens when you change it, is in the [parameter guide](parameters.md).

## 3. Candidate genes and regions

1. **Alignment.** Every assembly is aligned to the reference with minimap2 (preset
   `alignment.minimap2_preset`, default asm5, which accepts about 5 % sequence divergence). All alignments go
   into one BAM file.
2. **Depth.** `bedtools genomecov -d` gives the number of aligned assemblies at every reference base.
   A base counts whatever the alignment looks like: partial and split alignments add depth too.
3. **Intermediate-depth stretches.** Bases with *lo*·*N* ≤ depth ≤ *hi*·*N* are joined when they are at most
   `depth.merge_distance` (default 2) bp apart; stretches longer than `depth.min_region_length` (default 200) bp are kept.
4. **Gene annotation.** The reference is annotated with AUGUSTUS; these gene models are the units of the
   analysis. RefSeq genes are used for the result tables and GO lists.
5. **Candidate genes.** An AUGUSTUS gene is a candidate when it is longer than
   `candidates.min_gene_length` (default 300) bp, at least `candidates.min_overlap` (default 100) of its bases lie in
   intermediate-depth stretches, and the mean depth over those bases is strictly between *lo*·*N* and *hi*·*N*.
6. **Candidate regions.** Candidate genes on the same sequence whose positions in the gene order differ by
   at most `candidates.merge_rank_distance` (default 2; with 2, adjacent or with one gene in between) are merged into
   one region, named `<first gene>-<last gene>`.

## 4. Flank and allele-group checks

For each region (code: `positions.analyze_candidates`):

1. **Flank window.** The *k* genes upstream and the *k* genes downstream of the region. A region with no flank
   gene on one side is dropped (`at sequence end`).
2. **Flank depth.** The mean depth of the flank genes on one side, taken over the flank genes that exist,
   must be at least *f*·*N* on at least one side (`flank depth`); with `flanks.depth_rule: both` on both sides.
3. **Allele groups.** An assembly belongs to the **reference group** when one single alignment covers the
   whole region and its aligned length on the assembly is at least *r* times the region length. All other
   assemblies form the **divergent group**. With `flanks.group_by: coverage` an assembly is in the
   reference group when its alignments together cover at least a fraction *c* of the region, so an
   alignment split by an indel or a contig break still counts (see "Long merged regions" below).

   <img src="img/grouping.svg" width="820" alt="Three assemblies under the two grouping rules: A, one alignment over the whole region, is in the reference group under both; B, two alignment pieces covering 96 %, is divergent under region and reference under coverage; C, not aligned in the region, is divergent under both.">

4. **Anchors.** For each assembly, the outermost upstream and outermost downstream flank gene that one of
   its alignments fully covers (with aligned length at least *r* times the gene) are its anchors. The
   anchors must lie on the same contig, and the distance between them must differ from the reference
   distance by less than `flanks.max_interval_difference_pct` (default 250 %). Assemblies that fail are not
   counted.
5. **Group sizes.** The region is kept when both groups have at least one assembly (`empty allele group`),
   at least *a*·*N* assemblies have anchors (`too few assemblies`), and each group has at least *g*·*N*
   assemblies (`small allele group`).

Every dropped region is written to `results/dropped_candidate_regions.tsv` with its reason and numbers.

## 4a. Insertions relative to the reference (optional)

With `insertions.enabled: true` (default false) `balsel` also looks for loci where the divergent allele is an
**insertion**: some assemblies carry extra sequence that the reference lacks. That sequence has no reference
bases, so the depth does not drop and sections 3-4 miss it. The unit is then the gap between two reference
bases (code: `insertions.py`):

1. **Breakpoints.** Every insertion of at least `insertions.min_length` (default 200) bp in an assembly, read
   from the BAM of step `align` in two forms: an `I` operation inside one alignment, or two alignments of
   one contig (primary and supplementary, same strand) that meet on the reference within
   `insertions.breakpoint_window` (*w*, default 50) bp but are separated on the contig. Per reference base:
   `insertions/insertion_calculation/insertion_breakpoints.txt` (sequence, base before the insertion, number
   of assemblies, insertion lengths).
2. **Sites.** Breakpoints of different assemblies at most *w* bp apart are one site (in repeats the same
   insertion is placed a few bases apart).
3. **Reference assemblies.** At each site, an assembly is a reference assembly when one alignment runs
   through the site and *w* bp on both sides without an insertion of at least `min_length` there. Their
   number plays the role of the depth: a site is a candidate when it lies between *lo*·*N* and *hi*·*N*.
   The carriers are not counted, because they may carry different insertions (several haplotypes) at one
   site; the site table lists the number of carriers and the minimum, median and maximum insertion length.
   All sites: `insertions/insertion_calculation/insertion_sites.tsv`.
4. **Region.** A site inside a gene becomes the region of that gene (named after the gene), as a
   candidate gene would; a site between genes is a region of its own, named `<gene before>-<gene after>`, and
   those two genes are the first flank genes. A site counts as inside a gene when an AUGUSTUS or a RefSeq
   gene contains it (a site right before a gene start is between genes); when only a RefSeq gene does (AUGUSTUS split or missed it), the two neighbouring
   AUGUSTUS genes stand for the host gene. When two sites give the same region, the one whose number of
   reference assemblies is closest to *N*/2 is kept, the other is dropped (`same region as another site`).
5. **Flank and group checks** as in section 4, with one difference: the reference group is the reference
   assemblies of step 3, the divergent group every other assembly (as in the depth analysis). Assemblies
   whose contig breaks at the site fall out at the anchor check (no shared contig for both anchors). The
   insertion adds its length to the anchor interval of the divergent group, so insertions longer than
   about 2.5 times the flank span fail `flanks.max_interval_difference_pct`. The divergent group can
   therefore hold assemblies that do not carry the insertion of at least `min_length` (a shorter or
   different sequence, or no continuous alignment); the result table gives
   `insertion_carriers_with_anchors`, the carriers among the divergent assemblies with anchors, and a
   region is kept only when they are at least `insertions.min_carrier_fraction` × N (default 0.1).
6. **Characterisation** (section 5) runs on the kept insertion regions with one change for sites between
   genes: there is no reference gene at the site, so the two neighbouring genes are used as the conserved
   anchors (the anchor search starts at them, not one gene further out), and the idiomorph genes are only
   the genes predicted inside the insertion. The reference group then has no gene there (`no_gene`). In the
   result table these regions have no `RefSeq_genes`; their neighbours are listed as `flanking_genes`.
   For a site inside a gene the host gene (or, for a RefSeq host, the two neighbouring AUGUSTUS genes) is
   the candidate gene, annotated in both groups, as in the depth analysis. Up to
   `insertions.max_reference_gene_tries` (default 5) genes are tried per side; regions without an anchor
   are listed in `insertions/results/regions_without_anchor.tsv` with the side that failed.

All outputs of the insertion analysis go to `<base_path>/<species>/insertions/`, with the same layout as the
depth analysis (`results/`, `temp/`, `extract_sequences/`, `interpro_analysis/`, `statistics_data/`,
`go_analysis/`); the result table is `insertions/results/<species>_final_insertions.xlsx`. The depth results
are never overwritten. Shared inputs (assemblies, reference, BAM, gene depth) are not copied.

## 5. Sequences, clinker and InterPro

For each kept region:

1. Using the anchor coordinates, the region plus *e* on each side is extracted from up to *m* randomly drawn
   assemblies per group (random seed `seed`, default 42) and from the reference, and annotated with AUGUSTUS.
2. clinker draws the gene order of these sequences (`results/clinker_results/`), linking genes with a
   protein identity of at least `clinker.identity_visualization` (default 0.3).
3. Up to *s* assemblies per group in total are compared with clinker at the identity cut-off
   `clinker.identity_data` (default 0.01). Starting next to the region and moving outwards, the first reference
   gene with an identity of at least `interpro.high_threshold` (default 0.85) in at least a fraction
   `interpro.ratio_threshold` (default 0.6) of the assemblies of both groups is the conserved anchor on that side;
   up to `interpro.max_reference_gene_tries` (default 4) genes are tried per side. The genes between the two
   anchors in each assembly are the idiomorph genes.
4. Their proteins are annotated with InterProScan (databases `interpro.applications`, default Pfam), and the
   domains are tabulated per region and allele group (`results/interpro_annotation.xlsx`).

## 6. Known limitations

From the thesis:

- **Population structure.** Cryptic species or strongly separated subpopulations create many regions with
  an intermediate frequency of divergent sequence. In the phase 4 test, 90 % of the 724 *N. crassa*
  regions were driven by five divergent assemblies ([species_test](species_test/README.md)).
- **Insertions.** A divergent allele that aligns as an insertion does not lower the depth and is missed by
  the depth analysis; `insertions.enabled` finds such loci (section 4a). Transposon insertions at an
  intermediate frequency pass the same checks, so their InterPro domains (transposase, reverse transcriptase)
  should be checked.
- **Interpretation.** Intermediate-frequency divergent alleles can also come from recent selection or
  migration, not only long-term balancing selection.
- **Annotation.** Differences between AUGUSTUS and RefSeq gene models can misplace a region.

Found in this project:

- **Only the reference allele is seen.** The groups are "like the reference" against "everything else".
  If the reference allele is rare (below *lo*·*N*, default 0.2 *N*) or nearly fixed (above *hi*·*N*), the locus is not found.
- **Long merged regions.** Depth is counted per base, but the reference group needs one alignment over the
  whole region. In long regions (tens of kb, several genes) an indel or contig break splits the alignment,
  and strains with the reference allele end up in the divergent group. Such regions either fail the
  group-size check or pass with an unbalanced split, so their group sizes should be read with care.
  `flanks.group_by: coverage` counts split alignments; it is off by default because it changes results,
  and because it misses short presence/absence differences (a deletion of less than 1 − *c* of the region
  leaves the divergent group empty); see the
  [comparison](phase4_scaling/README.md#grouping-rule-region-against-coverage-phase-5).
- **Assembly list.** Every assembly counts towards N. A misassigned assembly (in phase 4 an NCBI
  *A. fumigatus* entry that aligned to 0.02 % of the reference) or a set of near-identical strains (clones,
  serial isolates) shifts the depth window and the group counts. Check the list before running
  ([user_guide.md, 2.1](user_guide.md#21-assemblies)).
- **Small N.** With N = 10 one assembly per group is enough to pass the group-size check, so results are
  noisy. The thesis found 75-80 % sensitivity with about 30 genomes and 80-90 % with more than 100.

## 7. Open questions

Recorded for later decisions; nothing in the code depends on them yet.

- **Alignment quality (MAPQ).** Depth and allele groups count every alignment, whatever its mapping
  quality, and supplementary alignments count too (the thesis code has a commented-out filter at
  `analyze_position.py:54`). Alignments of paralogs, transposons or other repeats with MAPQ near 0 can raise
  the depth of a reference gene or create intermediate depth in gene families. A `depth.min_mapq` setting
  (default 0, the current behaviour) was discussed on 2026-12-09 and postponed by Zhaoqi Leng. Because
  minimap2 places MAPQ 0 alignments by sequence name among equal hits, renaming the contigs (as local
  assembly inputs do) can shift such depth slightly: the *C. parasitica* rerun with local files lost one of
  37 regions near the thresholds ([details](species_test/README.md#rerun-with-the-phase-6-version)).
- **Allele grouping in long regions.** The default rule (`group_by: region`, one alignment over the whole
  region) undercounts the reference group in long merged regions. The optional `group_by: coverage`
  (alignments together cover a fraction *c* of the region) fixes that but hides short presence/absence
  differences: on 50 and 100 *A. fumigatus* genomes it gained 2-3 regions and lost 6-8
  ([comparison](phase4_scaling/README.md#grouping-rule-region-against-coverage-phase-5)). A rule that
  measures coverage only inside the candidate genes, or on the intermediate-depth bases, may avoid both
  problems; it has not been tested. On 2026-12-09 Zhaoqi Leng decided to keep `region` as the default and
  record this question.

## 8. Changes from the thesis code

`balsel` reproduces the thesis code's outputs file by file on the 10-genome *A. fumigatus* test set, except
for these fixes, each approved before it was made. Details and evidence are in
[phase2_test_run/bug_log.md](phase2_test_run/bug_log.md) and [phase3_refactor](phase3_refactor/README.md).

| id | change | effect on results |
|---|---|---|
| B1 | the upstream flank window started one gene too close (it contained the candidate gene) | flank checks use the five genes the thesis describes |
| B2 | contig names were cut at `_` and matched as substrings | the right contig is extracted when names contain `_` |
| B10 | fixed random seed and `PYTHONHASHSEED=0` | the drawn assemblies, plots and InterPro tables are reproducible |
| P2-07..09 | InterPro-stage protein extraction lost single-line sequences and passed non-FASTA files | proteins that were lost are now annotated |
| B24 / P2-N1 | flank windows found by gene ID instead of coordinates | regions at sequence starts are no longer lost; regions without flanks are dropped with a reason |
| P2-R4 | region gene lists use interval overlap | RefSeq genes that contain a whole region are listed |
| P3-Q1 | InterPro domains ordered by position; rows sorted by assembly | the annotation table no longer depends on InterProScan's output order |
| P3-Q3 | flank depth is the mean over the flank genes that exist, not divided by 5 | near sequence ends more regions can pass |
| (phase 4) | RefSeq genes with several mRNAs are listed once | no duplicate gene IDs in the tables |
| (phase 4) | the alignment step sorts in a fresh temporary folder and checks the BAM | a rerun after an interrupted job can no longer lose alignments silently |

The original thesis scripts, with only the first four fixes, are kept in [`legacy/`](../legacy/README.md).
