# Phase 1: code review

- Code: [`BenAuxier/long_term_balancing`](https://github.com/BenAuxier/long_term_balancing) commit `f7ffb5a`, directory `extract_allele/Scripts/input_merged_region/` (15 .py files, about 5,560 lines; plus 9 old scripts in `not_used/`). Cloned only to read; nothing was changed.
- Thesis: Zhaoqi Leng, *Genome-wide depth-based identification of long-term balancing selection in fungi reveals its unexplored genomic features*, MSc thesis, WUR, 2026-01-19 (section 2 Methods, p9–13; the results and discussion were also used).
- Evidence tags: **[code]** read from the code; **[verified]** ran a minimal example; **[thesis pN]** thesis text; **[docs]** tool documentation; **[guess]** my inference, with how to verify it.

| Document | Content |
|---|---|
| [01_code_structure.md](01_code_structure.md) | File list, module call graph, function call tree (Mermaid), entry points |
| [02_data_flow.md](02_data_flow.md) | Data-flow diagram from inputs to final outputs (Mermaid) and details of 26 intermediate files |
| [03_pipeline_logic.md](03_pipeline_logic.md) | External tools, parameters and thresholds of each step (with line numbers) and their biological meaning (citing the thesis) |
| [04_run_analysis_parameters.md](04_run_analysis_parameters.md) | `run_analysis.py` arguments, and the hidden parameters hard-coded in function bodies |
| [05_issues.md](05_issues.md) | Issue list: hard-coded paths, 29 potential bugs, dead code, duplicated logic, performance, thesis/code differences (F1–F11), open questions |
| [06_method_explained.md](06_method_explained.md) | The method explained in plain language, with the main thesis results |
| [07_paper_code_mapping.md](07_paper_code_mapping.md) | Thesis methods vs code, item by item (33 + 9 items) |
| [08_figure11_metrics_check.md](08_figure11_metrics_check.md) | Check of thesis Figure 11: FDR and FPR used the wrong formulas; corrected values for all four species |

## Key points

1. **The code is the version used for the thesis.** After the thesis date (2026-01-19), all changes to `run_analysis.py` are comments; every other main-pipeline module was last changed before the thesis [checked in git history].
2. **The depth window is 20–80%, not 30–60%.** Thesis p10 and the code `run_analysis.py:112-113` agree.
3. **The thesis and the code differ in 5 thresholds or settings**, all in the idiomorph annotation step and the flank filter: conserved flanking gene identity 80% vs 85% and fraction 80% vs 60%, homolog identity 30% vs 40%, PROSITE vs Pfam, and the meaning of "or" in the flank depth filter (`05` F1–F5).
4. **Two result-changing code bugs, verified with minimal examples**: the upstream flank window is shifted by one, so the first candidate gene is treated as an upstream flank (B1); and contig names are truncated and then matched as substrings, so contigs with underscores in their names can be extracted wrongly (B2).
5. **Reproducibility**: the strains used for clinker and InterPro are drawn at random with no fixed seed (B10), so a baseline run could not be reproduced exactly in phase 3.
6. **Thesis Figure 11 uses wrong FDR/FPR formulas** (B26). The R plotting script reads the columns written by `a_validate_tool.py` directly. Sensitivity and FNR are fine; corrected FDR values are in `08`.
7. **Expectation**: thesis p19 shows FDR >0.1 with 10–20 genomes, so the 10-genome run in phase 2 will differ clearly from the thesis's 65 A. fumigatus candidate genes.

## Decisions at checkpoint 1 (Zhaoqi Leng)

| # | Decision |
|---|---|
| D1 | Where the thesis and the code differ, the **code** is authoritative (F1–F5 keep the code values). |
| D2 | The depth window is **20–80%**, and it must be **configurable**. |
| D3 | **Fix the random seed.** |
| D4 | The two result-changing bugs (B1, B2) are **fixed when there is clear evidence**, and each fix is documented. |
| D5 | The old A. fumigatus assembly list **included Af293's own GCA** (`GCA_000002655.1`). |
| D6 | **InterProScan must be installed** (with micromamba on Pegasus), so phase 2 runs the full pipeline. |
| D7 | Pegasus uses **SLURM**; tools are installed with `/CCAS/home/g40849218/micromamba`. |
| D8 | Everything on GitHub is written in **English**. |

Open questions are listed in `05_issues.md` section G.
