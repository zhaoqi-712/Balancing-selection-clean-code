# 6. The method in plain language

Sources in brackets: [thesis pN] is your thesis, [code] is the original repository code, [guess] is my inference.

## What we are looking for

**Balancing selection** keeps two or more allele types at a locus side by side for a long time, instead of one replacing the other [thesis p6]. If they coexist long enough, the allele types accumulate so many mutations that even their DNA sequences no longer align with each other. Such highly divergent alleles are called **idiomorphs** [thesis p6].

Classic examples in fungi [thesis p7]:

- **mat genes (mating type)**: only individuals with different idiomorphs can mate, so the rarer type finds partners more easily and is maintained by negative frequency-dependent selection.
- **het genes (heterokaryon incompatibility)**: when hyphae carrying different idiomorphs fuse, the cells die. This can stop pathogens spreading between individuals, and the rarer type is fused less often and benefits.

Traditional methods find balancing selection with SNPs and sliding-window statistics, but idiomorphs do not align with each other at all, so SNPs cannot see them [thesis p6]. Your method fills this blind spot.

So the target signature is: **the flanking genes are conserved within the species, the middle segment looks like the reference in some strains and completely different in others, and neither type is rare.**

## Core idea: use "how many strains align" as the signal

1. **Align the complete genome assemblies of many strains to one reference genome** (Af293 for A. fumigatus). minimap2's asm5 mode only accepts about 5% sequence divergence [thesis p9].
2. **Count how many strains cover each reference base**, i.e. the "depth" [code `bedtools genomecov -d`].
   - Conserved region: almost every strain aligns, depth close to N.
   - Balancing-selection locus: strains of the reference type align, divergent strains do not, so only part of N [thesis p9, Fig 1B].
   - The reference itself carries the rare type: very low depth. Like conserved regions, this is not a target [thesis p9].
3. **Bases with depth between 20% and 80% of N are "intermediate depth"** [thesis p10; code `run_analysis.py:112-113`]. (The 30–60% you remembered matched neither the thesis nor the code, and you confirmed 20–80%. The 30% may come from the later rule "at least 30% of assemblies must have anchors on both sides" [guess].)
4. **Join runs of intermediate-depth bases into regions**: gaps ≤2 bp count as continuous [thesis p10], and regions must be longer than 200 bp [code; the thesis text gives no number].
5. **Find candidate genes**: the reference is re-annotated with AUGUSTUS [thesis p9]; genes overlapping intermediate-depth regions by ≥100 bp are candidates [thesis p10]; the code also requires genes longer than 300 bp [code].
6. **Merge into candidate loci**: candidate genes that are adjacent, or separated by one gene, form one region [thesis p10, Fig 1D], because a locus may hold several genes, such as the two mat genes of A. fumigatus [thesis p14, Fig 4C].

At this point we have loci that "look right".

## Validation: both sides must "clamp" the locus

7. **Check the depth of the 5 genes on each side.** Regions with very low flank depth (<20%) are complex and hard to interpret, and are excluded [thesis p10-11]. (The code only excludes when both sides are low; the thesis wording can be read two ways, see `07` #12. Per Zhaoqi Leng's decision, the code behaviour is kept.)
8. **Split strains into two groups** [code]: strains that align across the whole candidate region are the **reference type**; all others are the **divergent type**.
9. **Find anchors for each strain** [thesis p11, Fig 2A]: among the 5 upstream genes, take the one **farthest from the candidate region** that this strain aligns to; the same downstream. The alignment's CIGAR converts the anchor to coordinates in this strain's genome. The code also requires both anchors on the same contig, and the anchor-to-anchor distance to differ from the reference by <250% [code; not in the thesis].
10. **Count check**: regions where fewer than 30% of strains have anchors on both sides are excluded [thesis p11]; the code also requires each group to have ≥10% of N [code].

Regions that pass are the final candidates, written to `{species}_final_candidates.xlsx`.

## Plots and interpretation

11. **Extract and plot** [thesis p11, Fig 2B-D]: using the anchor coordinates, extract this segment from each strain (plus 5 kb on each side [code]), draw 7 random strains per group, add the same segment of the reference, annotate with AUGUSTUS, and plot the gene arrangements with **clinker**.
12. **Find the idiomorph boundaries and annotate them** [thesis p11-12, Fig 2E-F]: clinker computes pairwise protein similarity between all genes. Moving outward from the candidate region, the first gene that is highly conserved in most strains of both groups becomes the "conserved flanking gene". The genes between the two conserved flanking genes of each strain are taken, their protein sequences extracted and annotated with InterProScan, and the results summarised. (The thresholds of this step differ between the thesis and the code, see `07` #27–#31; the code values are kept.)
13. **Manual review**: the results section of the thesis shows typical examples chosen after looking at the clinker plots by hand [thesis p14].

## One-sentence summary

> Align many strains' genomes to Af293; genes where **only 20–80% of strains align** are candidates; then require **genes on both sides that align and can serve as anchors**, and **enough strains with anchors on both sides**; finally extract this segment from each strain, plot it with clinker, see which genes sit in the middle with InterPro, and judge by eye.

## Main results in the thesis (as a reminder; all from the thesis)

- The method was evaluated by sub-sampling in 4 species: sensitivity was about 75–80% with 30 input genomes and about 80–90% with >100; FDR was >0.1 with 10–20 genomes [thesis p19]. Phase 2 uses only 10 genomes, so **expect many false positives and misses**. (Note: the thesis FDR values are computed with the wrong formula, see `08_figure11_metrics_check.md`; the corrected FDR at 10 genomes is higher.)
- Across 14 species, candidate genes made up 0.20–6.00% of protein-coding genes; **A. fumigatus had 65 of 9,823 genes (0.66%)** [thesis p21, Table 1].
- The negative control A. niger (which contains several cryptic species) had 43.70% of its genes selected, showing that **population structure causes many false positives** [thesis p21, p31].
- Types of candidate result: idiomorphs (including the A. fumigatus mat genes, Fig 4C), gene presence/absence polymorphisms, Starship transposon insertions (A. fumigatus, Fig 5C), three or more idiomorphs, chromosomal inversions/translocations, length polymorphisms of intergenic regions [thesis p14-18].
- Known issue: disagreements between AUGUSTUS and RefSeq annotations cause misclassification (Fig 10) [thesis p18, p31].

## Assumptions and limitations of the method

Stated in the thesis:
- Population structure (cryptic species, strongly differentiated subpopulations) makes "intermediate frequency + high divergence" common across the genome [thesis p31].
- A divergent allele that aligns as an insertion does not lower depth and is missed [thesis p31].
- The effect of assembly fragmentation has not been evaluated [thesis p29].
- A divergent allele at intermediate frequency may also come from recent positive selection or a balance between gene flow and selection, not necessarily long-term balancing selection [thesis p27].

Inferred from the code ([guess], to be checked in phase 2):
- Only "reference type vs everything else" is visible. If the reference's type has a frequency <20% or >80%, the locus cannot be detected.
- No random seed was fixed for the plot and InterPro sampling, so each run draws different strains. (Fixed from phase 2 on.)
- With a small N (e.g. 10), one strain per group is enough to pass, so results are noisy.
