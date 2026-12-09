# 5. Issue list

Severity: 🔴 may change results / crash the pipeline; 🟠 wrong in edge cases or hurts reproducibility; 🟡 code quality, performance, readability.
Evidence tags as in `03_pipeline_logic.md`: **[verified]** ran with a minimal example; **[code]** read from the code, logic is certain but not run; **[docs]** external tool documentation; **[thesis pN]**; **[guess]** my inference, with how to verify it. Phase 2 checks them one by one on a real run.

**Decisions from Zhaoqi Leng (checkpoint 1)**, referenced below:
- D1: where the thesis and the code differ, the code is authoritative.
- D2: the depth window is 20–80%, and it must become configurable.
- D3: fix the random seed.
- D4: the two result-changing bugs (B1, B2) are fixed when there is clear evidence, and each fix is documented.
- D5: the old A. fumigatus assembly list did include Af293's own GCA.
- D6: InterProScan must be installed, so phase 2 runs the full pipeline including step 5.

## A. Hard-coded paths

The main pipeline `run_analysis.py` has no hard-coded paths itself (everything is built from `--base_path`), but the sub-directory layout is fixed. These absolute paths are hard-coded:

| File:line | Path | Impact |
|---|---|---|
| `go_annotation.py:245` | `/lustre/BIF/nobackup/leng010/dataset/go_term/go.obo` | 🔴 inside a **function body**, not `__main__`; breaks on any other server |
| `go_annotation.py:280` | `/lustre/BIF/nobackup/leng010/test` | 🟠 in `__main__`; `base_path` cannot be passed on the command line |
| `a_validate_tool.py:335` | `/lustre/BIF/nobackup/leng010/test/{species}_test` | 🔴 inside the body of `loop_whole_analysis()` |
| `a_validate_tool.py:520-525` | same as above + `…/statistics_data/all_candidate_genes.txt` | 🟠 `__main__` |
| `depth_calculation.py:287`, `prepare_alignment.py:341`, `make_outputs.py:789,804`, `visualization_clinker.py:129`, `sta_summary.py:112-113`, `load_reference.py:233`, `load_clinker_csv.py:959,981`, `doublecheck_alignment.py:65`, `identify_het_gene.py:10` | `/lustre/BIF/nobackup/leng010/...` | 🟡 all in `__main__` debug snippets |
| `go_annotation.py:114` | `emapper.py`; a comment says to run `conda activate eggnog` first | 🟡 environment dependency documented only in a comment |

Other fixed structure: `{base_path}/genome_accessions/{species}.txt`, every intermediate directory name, and `interproscan.sh` must be on `PATH`.

## B. Potential bugs

| # | Level | Location | Problem | Impact |
|---|---|---|---|---|
| B1 | 🔴 [verified] | `analyze_position.py:243-247` `find_position_seq()` | The test `genes[i-1].start <= start <= genes[i].start` uses `start` = start of the first candidate gene k, so both `i=k` and `i=k+1` match and the last assignment wins → `up_position = k+1`. The upstream window becomes `[k-4 … k]`: **the first candidate gene itself is treated as the nearest upstream flank**, and the real 5th upstream gene `k-5` is missed. The downstream window is correct. Test with 20 fake genes: candidate region g10–g11, upstream returned `g6,g7,g8,g9,g10`, downstream returned `g12…g16` | [code] A candidate gene is mixed into the mean flank depth; when only the nearest "upstream gene" aligns, the anchor lands on the candidate gene itself. [guess] Most regions anchor on the farthest gene g6, so the effect is small. To verify: in phase 2 count regions whose upstream anchor has rank 5. Thesis p11 says "five upstream genes", so this is a code bug. **To be fixed in phase 2 (D4)**, with a run without the fix to measure the effect |
| B2 | 🔴 [verified] | `analyze_position.py:65-67` + `make_outputs.py:168` | The contig name is taken as the last field of `read_name.split("_")`. Names containing underscores are truncated: `NW_012345.1` → `012345.1`, `scaffold_12` → `12`. `extract_allele_sequence()` then looks up the contig with a **substring match** `seq in record.id`, so `"12"` matches the first sequence whose name contains 12 | [code] Assemblies with underscores in contig names get the wrong contig extracted. [guess] GenBank contig names such as `CM…`/`JA…` have no underscores, so most A. fumigatus GCA assemblies are unaffected. To verify: after choosing assemblies in phase 2, check the original contig names with `grep '>' *.fna | grep -c _`. **To be fixed in phase 2 (D4)** if any selected assembly is affected, or as a safe no-op fix otherwise |
| B3 | 🟠 [code] | `depth_calculation.py:143` | A BED interval's length is `end - start`, but the code uses `end - start - 1` and then `> 200` | Effectively requires ≥ 202 bp, 1 bp off from ">200". The thesis text gives no length threshold (Fig 1C only mentions exclusion by length). A fix changes borderline results and needs your approval |
| B4 | 🟠 [code] | `depth_calculation.py:101` vs `merge_region.py:70` | Base level uses `lower ≤ d ≤ upper` (closed); gene level uses `lower < mean < upper` (open) | When N makes the bounds integers (e.g. N=10 → 2 and 8), genes whose mean depth is exactly 2.0 or 8.0 are dropped. Inconsistent logic |
| B5 | 🟠 [code] | `analyze_position.py:321-322` | Mean flank depth is `sum / up_num` instead of dividing by the actual number of genes | Near chromosome ends, with fewer than 5 flanking genes, the mean is underestimated and the region is more likely to be filtered out |
| B6 | 🔴 [code] | `make_outputs.py:282` | Only `reference_genome` (the GCF accession) is excluded. If the list contains the GenBank version of the reference, `GCA_000002655.1`, it is counted in N, adds to depth, and is extracted as a ref-group member | Affects depth thresholds and group counts. [guess] If included, it always falls in the ref group, like an extra sample that "always aligns". **Zhaoqi Leng confirmed the old list included it (D5)**, so the thesis results include this effect |
| B7 | 🟠 [code + docs] | `prepare_alignment.py:270`, `analyze_position.py:54-55` | `--secondary=no` drops secondary alignments, but supplementary ones remain; the code in `extract_align_seq()` that filtered secondary/supplementary is commented out | [docs] genomecov counts supplementary alignments ([Biostars 220499](https://www.biostars.org/p/220499)). Repeated pieces of one assembly can push depth above 1, and the same assembly can appear twice in one interval. [guess] Small effect; how to verify: see 03 §3.1 |
| B8 | 🟠 [code] | `prepare_alignment.py:66-67`, `calculate_genome_number()` | A failed download only prints an error and continues, but N is still the number of lines in the list | Thresholds use N while fewer assemblies were aligned → the whole depth distribution shifts down and results change silently |
| B9 | 🟠 [code] | `make_outputs.py:192-200` | When an assembly is not found it prints a warning and then does `matches[0]` → `IndexError` | Crash |
| B10 | 🔴 reproducibility [code] | `analyze_position.py:393` | `random.sample` with no random seed | clinker plots and InterPro results differ on every run, so **phase 3 cannot compare with the baseline exactly**. The seed is fixed before the phase 2 baseline run (D3) and recorded as a change |
| B11 | 🟠 [code] | `load_clinker_csv.py:166-174` | Reference genes are sorted as **strings** (`"g10.t1" < "g9.t1"`) and located with the substring test `query_gene in gene`; `count_similar_genes()` uses `str.contains` (regex + substring, so `g12` matches `g123.t1`) | Wrong anchor when gene numbers cross a digit boundary (e.g. g999→g1000) or share a prefix |
| B12 | 🟠 [code] | `load_clinker_csv.py:215-238` | In `find_intermediate()`, `start_pos`/`end_pos` are not initialised, so a miss raises `UnboundLocalError`; gene order follows the order in the clinker table, not genomic position (a comment says "should be ok") | Crash, or an inaccurate intermediate gene set |
| B13 | 🟠 [code] | `load_clinker_csv.py:500-514` | `candidate_dict` is only assigned inside the loop; if no region finds an anchor → `UnboundLocalError` | Likely with a small data set (10 genomes) |
| B14 | 🟠 [code] | `visualization_clinker.py:124` | `run_clinker_data()` returns `output_data`, which is undefined when there are no sub-directories | Crash (the return value is unused, but the exception is raised) |
| B15 | 🟠 [guess] | `load_clinker_csv.py:561` | When a row of the InterProScan TSV has no 14th column (GO), `row_dict["go_terms"]` → `KeyError` | Depends on the InterProScan output format. To verify: check the column count of each TSV row in phase 2 |
| B16 | 🟡 [code] | `make_outputs.py:58,552` | Gene/region overlap only checks whether the gene's start or end falls inside the region, missing long genes that span the whole region | RefSeq genes under-reported |
| B17 | 🟡 [code] | `make_outputs.py:354,390` | The `end` of the last annotation is used as the chromosome end when clipping the extraction range | Should use the `.fai` length |
| B18 | 🟠 [code] | `prepare_alignment.py:109-118` | `modify_name_path()` rewrites **every** `.fna` in the directory on every run. It only works now because files are re-downloaded every time; once "skip if downloaded" is added, prefixes get duplicated | Must be changed together with resume support in phase 3 |
| B19 | 🟡 [code] | many `subprocess.run` calls without `check=True` | Failures of `samtools faidx` (`run_analysis.py:89`), `cp`, `interproscan.sh`, `gffread`, `emapper.py` are not reported | Silent failures |
| B20 | 🟡 [code] | `make_outputs.py:708`, `load_clinker_csv.py:532` | `str.strip(".fa")` / `strip(".fasta")` strips a **set of characters** from both ends, not a suffix | Current file names happen to be unaffected; a name starting with a/f/s/t would break |
| B21 | 🟡 [code] | `sta_summary.py:77-79` | N is counted with `readlines()` (blank lines included), unlike `calculate_genome_number()` (blank lines excluded) | `depth_percentage` may be slightly off |
| B22 | 🟡 [code] | `analyze_position.py:49,120` | GFF is 1-based and pysam `fetch` is 0-based; coordinates are mixed directly | ±1 bp, almost no effect |
| B23 | 🟡 [code + PEP 701] | `merge_region.py:207` | Same-type quotes nested inside an f-string; **needs Python ≥ 3.12** | `SyntaxError` on older Pythons. Thesis p9 used Python 3.13.7, so no conflict |
| B24 | 🟡 [code] | `analyze_position.py:243-251` | `find_position_seq()` assumes the annotation is also sorted by end; when the candidate region is the first/last gene, `up_position`/`down_position` can be 0 and the region is dropped | Candidates at chromosome ends are missed |
| B25 | 🟡 [code] | `a_validate_tool.py:196` | `prepare_statistic_data()` receives `gene_depth` and `gene_region_depth` in swapped order | The validation tool's statistics files have their contents swapped |
| B26 | 🟠 [code + thesis p13 + R script] | `a_validate_tool.py:407,416` | TN is computed as `gene_num - num_BS_genes` (should be `gene_num - TP - FP - FN`); FDR as `FP / num_BS_genes` (should be `FP / (TP + FP)`); FPR is therefore also wrong | Thesis p13 defines TN as "genes in neither set"; the code does not match. **Confirmed**: the R script `test_pipeline_statistics.R` plots these columns directly, so thesis Figure 11 shows the wrong FDR/FPR. Corrected values are in [`08_figure11_metrics_check.md`](08_figure11_metrics_check.md) |
| B27 | 🟡 [code] | `doublecheck_alignment.py:54` | Calls `align_assemblies_to_reference()` with one argument missing | The module cannot run (not called by the main pipeline) |
| B28 | 🟡 [code] | `prepare_alignment.py:349-357` | `__main__` calls `prepare_analyze_alignment()` with completely wrong arguments | Debug code cannot run |
| B29 | 🟠 [docs + thesis p31] | `depth_calculation.py:17` | Without `-split`, `bedtools genomecov` counts deletions inside an alignment (CIGAR `D`) as covered ([docs](https://bedtools.readthedocs.io/en/latest/content/tools/genomecov.html)); likewise a divergent allele that aligns as an insertion (`I`) does not lower depth. Thesis p31 lists the latter as a limitation | A design issue, not a bug. [guess] Depth only drops where the alignment breaks. Your call whether to change it |

## C. Dead code / unused variables

| Location | Content |
|---|---|
| `test_script.py` | An old copy of `run_analysis.py` (the diff is comments only); the whole file can go |
| `identify_het_gene.py` | Only path variables |
| `doublecheck_alignment.py` | Imported by `run_analysis.py:31` but never called; also has a function with the **same name but a different meaning** as `make_outputs.annotate_file_path` |
| `depth_calculation.py:154` `filter_region_nucleotides_not_used()` | The name says it is unused |
| `make_outputs.py:327` `extract_reference_seq_augustus()` | Its call site is commented out |
| `prepare_alignment.py:312` `run_bedtools_depth()` | Only used in the broken `__main__` |
| `load_clinker_csv.py:801-950` `extract_domain_info`, `extract_genes_by_keywords`, `extract_by_multi_keywords` | Only used in `__main__` (het domain screening experiment) |
| `run_analysis.py:72` `filtered_region_nucleotides` | Wrong path and unused |
| `run_analysis.py:122` `transfer_id`, `:269` `low_threshold` | Unused |
| `run_analysis.py:150,163,217` `annotation_dict_refseq`, `mrna_dict`, `summary_genes` | Computed but unused |
| `run_analysis.py:99` `count_gff_features(gff_augustus)` | Only prints |
| `--ID_augustus_label` | Has no effect (see the parameter table) |
| `merge_region.py:22` `all_keys`, `load_reference.py:72` `attr_dict`, `load_clinker_csv.py:125-127` empty loop, `:418-420` commented-out string block | Leftovers |
| Docstrings that are wrong | `merge_region.py:4` and `analyze_position.py:376` say "not used", but both are used |

## D. Duplicated logic

| Duplicate | Location | Suggestion |
|---|---|---|
| The whole main pipeline | `run_analysis.py` / `test_script.py` / `a_validate_tool.py:52-198` | Write the pipeline once; the validation tool calls it with an assembly list |
| GFF parsing | `load_reference.read_gff` / `read_gff_augustus` / `go_annotation.find_background_genes` / `depth_calculation.calculate_average_depth` (reads it again with pandas) | One GFF reader |
| clinker calls | `run_clinker_visualization` / `run_clinker_data` are 90% the same | One function with a parameter for `-p` / `-o` |
| `find_genome_assembly_path` | `make_outputs.py:192` and `load_clinker_csv.py:295`, same name but different matching rules | Merge |
| `annotate_file_path` | `make_outputs.py:131` and `doublecheck_alignment.py:159`, same name, completely different behaviour | Rename |
| Downloads | `download_genomes` / `download_reference_genome` | Merge |
| Sequence extraction | `find_allele_sequence_inbetween` / `extract_sequence_interpro`; `extract_reference_allele_ref` / `_augustus` | Parameterise |
| Keyword filtering | `extract_genes_by_keywords` / `extract_by_multi_keywords` | Merge |
| AUGUSTUS runs twice | `prepare_augustus_reference()` predicts the whole reference twice, once for GFF and once for GFF3 | Run only `--gff3=on` and convert, halving the time. [guess] Both runs predict the same gene models in different formats; to verify: compare gene coordinates of both outputs in phase 2. Merging needs your approval |

## E. Performance bottlenecks (amplified by the large phase 4 data sets)

Complexity comes from [code]; the "scale" column is entirely **[guess]**, and phase 2 times each step to check it.

| Location | Problem | Scale |
|---|---|---|
| `depth_calculation.py:188` `filter_region_nucleotides()` | For a per-base file of ~29 million lines, each line linearly scans all regions of its chromosome: O(bases × regions) in pure Python | Probably the slowest step |
| `depth_calculation.py:30` `calculate_average_depth()` | Each transcript filters the whole chromosome's DataFrame with a boolean mask: O(genes × chromosome length), and it runs twice | ~10k genes × millions of rows |
| `bedtools genomecov -d` | One line per base (~29 Mb → ~1 GB of text); `sta_summary.count_base_depth` then reads the whole file twice with `readlines()` | Memory/IO |
| Whole-genome AUGUSTUS ×2 | See above | Hours |
| minimap2 | No `-t`, so the default thread count ([guess] 3) | Can be faster |
| `make_outputs.py:166` | Every extraction rescans the whole assembly with `SeqIO.parse` | Should use `samtools faidx` / `pysam.FastaFile` |
| `analyze_position.py:47,664` | The BAM is reopened for every query; `gene_data_dict` is rebuilt for every candidate region | Small |
| No resume support | Download, alignment and depth are always rerun; only AUGUSTUS and InterProScan check for existing output | Wastes a lot of time when debugging |

## F. Differences between the thesis and the code

The full item-by-item comparison is in [`07_paper_code_mapping.md`](07_paper_code_mapping.md). Following rule 7 they were listed, not decided. **Decision D1: the code is authoritative for F1–F5.**

| # | Item | Thesis | Code | Evidence |
|---|---|---|---|---|
| F1 | Identity of conserved flanking genes | >80% (p11) | ≥0.85 (`run_analysis.py:267`) | [thesis + code] |
| F2 | Fraction of assemblies in which the conserved flanking gene must appear | >80% (p11) | ≥0.6 (`run_analysis.py:271`) | [thesis + code] |
| F3 | Minimum identity of homologous genes | 30% (p12) | ≥0.4 (`run_analysis.py:268`) | [thesis + code] |
| F4 | InterPro database | PROSITE (p12) | Pfam (`load_clinker_csv.py:461-462,563-564`) | [thesis + code] |
| F5 | Flank depth filter | Excluded if "upstream **or** downstream" <20% (p10-11), readable as "excluded if either side is low" | Excluded only if both sides are <20% (`analyze_position.py:323`) | [thesis + code]; the thesis wording is ambiguous |
| F6 | Upstream window | 5 upstream genes (p11) | Actually 4 upstream genes + the first candidate gene (B1) | [verified]; fixed in phase 2 (D4) |
| F7 | Order of annotation and sampling | Annotate all extracted sequences, then draw 7+7 (p11) | Draw 7+7 first, then annotate only those | [thesis + code]; [guess] does not change the plot content |
| F8 | TN definition in the performance evaluation | Genes in neither set (p13) | `gene_num - num_BS_genes` (B26) | [thesis + code + R script] |
| F9 | Sub-sampling sizes | 10…200, 300 (p13) | Also 250 (`a_validate_tool.py:500`) | [thesis + code] |
| F10 | Filters in the code that the thesis does not mention | — | Gene length >300; region length >200; aligned length ≥90%; anchors on one contig; distance difference <250%; each group ≥0.1N; at most 4 anchor attempts; ≤15 assemblies per group for InterPro | [code] |
| F11 | Your recollection | 30–60% depth | Thesis and code both use 20–80%; Zhaoqi Leng confirmed 20–80% (D2) | [thesis p10 + code] |

## G. Questions for you, with the answers so far

1. **F1–F5**: which value wins where the thesis and code differ? → **Answered: the code (D1).**
2. Did `genome_accessions/aspergillus_fumigatus.txt` in earlier A. fumigatus runs include Af293's own GCA (`GCA_000002655.1`)? (B6) → **Answered: yes (D5).**
3. Where are the R scripts (Figure 11 performance, Figures 12-16 statistics, GO enrichment)? Did Figure 11 use the FDR/FPR columns from `a_validate_tool.py` directly, or recompute them in R? (B26) → **Answered: found under `Thesis_genetics/data/Genome/Analysis/`; Figure 11 uses the columns directly. See [`08_figure11_metrics_check.md`](08_figure11_metrics_check.md).**
4. Was the AUGUSTUS `--species` `aspergillus_fumigatus`? Which version? → Open. The old launcher uses `aspergillus_fumigatus`; phase 2 records the version installed.
5. The divergent group includes strains where the region is deleted. Thesis p15 and p28 present presence/absence polymorphisms as results, so I read this as intended; please confirm. → Open.
6. Should phase 2 run step (5) (InterProScan)? → **Answered: yes; install InterProScan with micromamba (D6).**
7. Are `go_annotation.py` (eggNOG + GO) and `a_validate_tool.py` in scope for phases 2/3? → Open.
8. Are the results of earlier runs on the WUR server (`/lustre/BIF/nobackup/leng010/test/`) still available? Thesis Table 1 reports 65 candidate genes for A. fumigatus (the thesis does not give the number of genomes used; p13 only says >100 per species). If the old `final_candidates.xlsx` exists, phase 2 can compare against it. → Open.
