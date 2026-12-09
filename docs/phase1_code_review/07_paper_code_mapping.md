# 7. Thesis methods ↔ code, item by item

**Thesis**: Zhaoqi Leng, *Genome-wide depth-based identification of long-term balancing selection in fungi reveals its unexplored genomic features*, MSc thesis, Wageningen University, 2026-01-19 (`Thesis_Zhaoqi.pdf`, section 2 Materials & methods, pages 9–13).
**Code**: `BenAuxier/long_term_balancing` commit `f7ffb5a` (2026-02-05).

**Version note (checked)**: after the thesis date, `run_analysis.py` was changed only in commits `7a162f4`, `0269c63` and `f7ffb5a` (2026-01-22 to 02-05), and `git diff` shows the changes are **all comments and docstrings** (plus the removal of one unused line, `CDS_dict = False`). Every other main-pipeline module was last changed before the thesis date. So the current code's logic is the logic used for the thesis. The only exception is `a_validate_tool.py`, which was still being edited on and after 2026-01-19 (see 7.3).

Legend: ✅ matches ⚠️ partly differs ❌ differs ➕ in the code but not in the thesis ➖ in the thesis but not in the code

## 7.1 Main pipeline

| # | Thesis text (page) | Code | Verdict |
|---|---|---|---|
| 1 | "implemented in Python (v3.13.7) and R (v4.4.1)" (p9) | The f-string syntax at `merge_region.py:207` needs Python ≥3.12, consistent with 3.13.7. The R code (plots) is **not in the original repository**; it was found in Zhaoqi Leng's local data folder | ✅ / ➖ R scripts kept outside the repository |
| 2 | Reference genome downloaded from NCBI, annotation re-predicted with AUGUSTUS (p9) | `download_reference_genome()` `prepare_alignment.py:120`; `prepare_augustus_reference()` `:304` | ✅ |
| 3 | Other assemblies downloaded from NCBI, quality from contig level to chromosome level (p9) | `download_genomes()` `:14`; assembly level is not checked | ✅ |
| 4 | minimap2 `-ax asm5`, "allows 5% sequence divergence" (p9) | `prepare_alignment.py:270`: `-ax asm5 --secondary=no` | ✅ ➕ `--secondary=no` not mentioned |
| 5 | Intermediate depth is 20–80% of the number of input assemblies (p10, Fig 1C) | `run_analysis.py:112-113`: `0.2N`, `0.8N`; closed interval at `depth_calculation.py:101` | ✅ |
| 6 | Per-base depth with `bedtools genomecov` (p10) | `depth_calculation.py:17` `genomecov -ibam -d` | ✅ |
| 7 | `bedtools merge -d`, allowing gaps of at most 2 bp between neighbouring positions (p10) | `depth_calculation.py:116`, `base_interval="2"` (`run_analysis.py:125`) | ✅ |
| 8 | Fig 1C shows regions filtered by "depth and length"; regions 3/4 are excluded | `filter_region_length()` keeps length >200 (actually `end-start-1 > 200`, `depth_calculation.py:143`) | ➕ 200 bp not in the text; ⚠️ off by 1 bp |
| 9 | Genes with "at least 100 bp overlapping" are candidate genes (p10) | `merge_region.py:66`: excluded if `included_bases < 100`, i.e. ≥100 | ✅ |
| 10 | (not mentioned) | Candidate gene length >300 bp (`merge_region.py:61`); mean depth of overlapping bases must lie in the open interval `(0.2N, 0.8N)` (`:70`) | ➕ |
| 11 | Candidate genes that are adjacent or separated by one gene are merged into candidate regions (p10, Fig 1D) | `merge_region.py:204` rank difference ≤2 | ✅ |
| 12 | "candidate regions with a relatively low (< 20%) average alignment depth across the five upstream **or** downstream genes were excluded" (p10-11) | `analyze_position.py:323`: kept if upstream mean ≥0.2N **or** downstream mean ≥0.2N, i.e. **excluded only when both sides are low** | ⚠️ The sentence reads two ways: "excluded if either side is low" (stricter) or "excluded only if both sides are low" (code). **Decision D1: keep the code behaviour** |
| 13 | (not mentioned) | Mean flank depth divides by a fixed 5, not the actual number of genes (`analyze_position.py:321`) | ➕ (issue B5) |
| 14 | Each assembly is checked for alignment to 5 upstream and 5 downstream loci (p11) | `find_position_seq()` builds the windows; **the upstream window is shifted by one**, including the first candidate gene and missing the 5th upstream gene (issue B1, verified) | ❌ code bug; **fixed in phase 2 (D4)** |
| 15 | Anchor coordinates in each assembly are computed from the CIGAR of the alignment file (p11) | `find_read_coordinate()` `analyze_position.py:103` | ✅ |
| 16 | "Among the successfully aligned … loci, the loci farthest from the candidate region were selected" (p11, Fig 2A) | `find_up_down_loci_one_status()` `:495-544` starts from the farthest gene and takes the first one that aligns | ✅ |
| 17 | (not mentioned) definition of "aligned" | The alignment must fully cover the gene (`:58-60`) and its length on the assembly must be ≥ 90% of the reference length (`:86`) | ➕ |
| 18 | (not mentioned) | Upstream and downstream anchors must be on the same contig (`:552-555`); the anchor-to-anchor distance must differ from the reference by <250% (`:587`) | ➕ |
| 19 | (not mentioned) definition of the ref/divergent groups | Assemblies that fully cover the whole candidate region (with ≥90% length) = ref group, the rest = divergent group (`:344-347`). This matches the idea of Fig 1B, but the text gives no operational definition | ➕ |
| 20 | Assemblies with no reference gene found on one side are excluded (p11) | `:549-550`, `continue` | ✅ |
| 21 | "candidate regions for which fewer than 30% of genome assemblies contained both upstream and downstream reference genes were excluded" (p11) | `:689`, `all_aligned_reads_number < 0.3N` | ✅ |
| 22 | (not mentioned) | Both groups must be non-empty (`:682`) and each group ≥ `0.3N/3 = 0.1N` (`:695`) | ➕ |
| 23 | "all extracted sequences were annotated using AUGUSTUS. **Subsequently**, seven … and seven … were randomly selected" (p11) | 7+7 are drawn first (`make_outputs.py:215`) and **only those are annotated** (`:248`) | ⚠️ Different order; no effect on the plot content ([guess]: AUGUSTUS predicts each sequence independently, so order does not matter), just less computation |
| 24 | The matching reference region is also extracted and added to the plot (p11) | `extract_reference_allele_augustus/_ref()` `:457,477`, one copy with the AUGUSTUS annotation and one with the RefSeq annotation | ✅ ➕ the RefSeq copy is not mentioned |
| 25 | clinker plots (p11); Fig 3 legend: links with identity <30% are not shown (p14) | `visualization_clinker.py:54` `-i 0.3` | ✅ |
| 26 | clinker compares the genes of all extracted sequences pairwise to find conserved flanking genes (p11) | `run_clinker_data()` `-i 0.01` → `load_clinker_csv.py` | ✅ |
| 27 | "conserved if its homologs with **more than 80%** sequence identity were detected in **over 80%** of both the reference and divergent genome assemblies" (p11) | `high_threshold = 0.85` (`run_analysis.py:267`); `ratio_threhold = 0.6` (`:271`); tested as `>= 0.85`, `>= 0.6` (`load_clinker_csv.py:145,197`) | ❌ **identity 85% vs 80%; fraction 60% vs 80%**. **D1: keep the code values** |
| 28 | "the closest conserved flanking genes" (p11, Fig 2E) | At most **4 genes** are tried outward from the region boundary (`load_clinker_csv.py:185`) | ➕ the limit of 4 is not mentioned |
| 29 | "identified the upstream and downstream genes most similar to the reference flanking genes, requiring a minimum sequence identity of **30%**" (p12) | `basic_threshold = 0.4` (`run_analysis.py:268`); `count_similar_genes()` uses `>= 0.4` | ❌ **30% vs 40%**. **D1: keep 40%** |
| 30 | Protein sequences of the genes between the two anchors are extracted (p12, Fig 2F) | `find_intermediate()`, `extract_aminoacid()` `load_clinker_csv.py:215,314` | ✅ (but see the ordering issue B12) |
| 31 | "functional annotation … using InterPro with **PROSITE**" (p12) | `interproscan.sh … -appl Pfam` (`load_clinker_csv.py:461-462`); only rows with `source == "Pfam"` are kept when reading (`:563-564`) | ❌ **PROSITE vs Pfam**. `git log -S'"Pfam"'` shows Pfam has been in the code since 2025-12-05; the variable names `prosite_*` in `extract_domain_info()` (`:801`) suggest PROSITE was used at some point ([guess]). **D1: keep Pfam** |
| 32 | The annotations of each candidate region across genomes are summarised (p12) | `output_annotation_results()` → `interpro_annotation.xlsx` | ✅ |
| 33 | (not mentioned) | At most 15 assemblies per group enter the InterPro analysis (`run_analysis.py:109`), also drawn at random | ➕ |

## 7.2 GO enrichment (thesis 2.3, p13)

| Thesis | Code | Verdict |
|---|---|---|
| gffread extracts all reference proteins and eggNOG-mapper annotates GO terms, as the background | `go_annotation.py:99,117`: `gffread -y`, `emapper.py --cpu 8 --go_evidence all`; `find_background_genes()` `:193` | ✅ (standalone script, not part of `run_analysis.py`) |
| The test set is the reference idiomorph of the candidate genes | `go_analysis/all_candidate_genes.txt` (`make_outputs.py:85-88`) = RefSeq locus_tags overlapping candidate regions | ✅ |
| GO enrichment tests and plots in R | **No R code in the original repository**; GO scripts were found in Zhaoqi Leng's local folder `Genome/Analysis/go_analysis/` | ➖ in the repository |

## 7.3 Performance evaluation (thesis 2.2, p13; results 3.2, p19-20)

| Thesis | Code | Verdict |
|---|---|---|
| A. flavus, A. fumigatus, F. oxysporum, S. cerevisiae; a "true set" is first built from all (>300) assemblies | `a_validate_tool.py:520-521` reads `…/{species}/statistics_data/all_candidate_genes.txt` as the true set | ✅ |
| Sub-sampling to 10, 15, 20, 30, 50, 75, 100, 150, 200, 300, 12 times each | `:500-501`: `[10, 15, 20, 30, 50, 75, 100, 150, 200, 250, 300]`, `replication = 12` | ⚠️ the code also has **250** |
| TN = "loci found in neither set" | `:407` `true_negative = gene_num - num_BS_genes`, i.e. "all genes − true set", without subtracting FP | ❌ does not match the thesis definition (issue B26) |
| Sensitivity, FNR, FDR and FPR are computed and plotted in R | `:410-419`: FDR = `FP / num_BS_genes`, while the standard definition is `FP / (TP+FP)`; FPR uses the wrong TN above | ❌ **Confirmed**: `test_pipeline_statistics.R` plots the `FDR` and `FPR` columns of `{species}_test_summary.csv` directly, without recomputing. Thesis Figure 11's FDR and FPR panels therefore use the wrong formulas. Corrected values: [`08_figure11_metrics_check.md`](08_figure11_metrics_check.md) |
| Sub-sampling | `sample_nonempty_lines(..., None)` (`:298`, `seed=None`), not reproducible | ➕ |
| (note) This file was still edited on and after 2026-01-19 (`eb534f8`, `a3e8445`) | Which version produced Figure 11 is uncertain | ❓ |

## 7.4 Your recollection vs the code vs the thesis

| Your recollection | Code | Thesis | Conclusion |
|---|---|---|---|
| Relative depth about 30–60% | 20–80% (`run_analysis.py:112-113`) | 20–80% (p10, Fig 1C) | Recollection was off; **20–80%** confirmed by Zhaoqi Leng (D2). The **30%** may come from another threshold, "at least 30% of assemblies have both upstream and downstream reference genes" (p11, `run_analysis.py:117`) [guess] |
| Conserved genes on both sides are used as anchors | There are two kinds of anchors: (a) the "farthest aligned flanking gene" from the BAM alignment, used to extract sequences; (b) the "nearest conserved gene" from clinker protein similarity, used to delimit the idiomorph for InterPro | Same as the code, at p11 and p11-12 | ✅ |
| Manual screening at the end | The code writes clinker HTML files and an InterPro summary table, with no automatic scoring | "These results were manually checked" (p14) | ✅ |

## 7.5 Differences that needed your decision (rule 7: list, do not decide)

| # | Difference | Decision (checkpoint 1) |
|---|---|---|
| 1 | **#27 conserved flanking gene thresholds**: thesis >80% identity, >80% of assemblies; code ≥85%, ≥60% | Keep the code values (D1); make them configurable in phase 3 |
| 2 | **#29 minimum homolog identity**: thesis 30%, code 40% | Keep the code value (D1) |
| 3 | **#31 InterPro database**: thesis PROSITE, code Pfam | Keep Pfam (D1) |
| 4 | **#12 flank depth filter**: does "upstream or downstream" mean "excluded if either side is low" or "excluded only if both are low"? | Keep the code behaviour, "excluded only if both are low" (D1) |
| 5 | **#14 upstream window shift (B1)**: a code bug, not a design choice. Fixing it changes some results | Fix in phase 2 with the evidence documented (D4); also run once without the fix to measure the effect |
| 6 | **7.3 performance formulas**: if Figure 11 used the FDR/FPR computed in the code, the values need recomputing | Confirmed that it did; recomputed in `08_figure11_metrics_check.md` |
