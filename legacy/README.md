# Legacy pipeline (original thesis code)

`input_merged_region/` is a copy of `extract_allele/Scripts/input_merged_region/` from
[`BenAuxier/long_term_balancing`](https://github.com/BenAuxier/long_term_balancing) at commit
`f7ffb5ae7598fcc6ffdc9934fb3bd2d9280301db` (2026-02-05). The original repository is read-only for this project.

It is kept so that the phase 2 baseline can be traced back to the exact thesis code, and so that the
phase 3 refactor (`src/balsel`) can be checked against it.

## Changes relative to the original

Every change is a separate commit and is listed here. Nothing else differs from the original.

| # | Commit subject | Files | Changes results? | Why |
|---|---|---|---|---|
| 0 | Import original pipeline | `load_reference.py:196-197` | No | Two code comments translated from Chinese to English (repository language rule). |
| 1 | Add --seed for reproducible sampling (B10) | `run_analysis.py` | Only which assemblies are drawn for clinker/InterPro; candidate list unchanged | `random.sample` had no seed, so plots and InterPro tables changed on every run. Default seed 42; the launcher also sets `PYTHONHASHSEED=0` because `set()` order feeds the sampling. Approved by Zhaoqi Leng (D3). |
| 2 | Fix upstream flank window off-by-one (B1) | `analyze_position.py:244-247` | Yes | The upstream window held genes [k-4 .. k] for a region starting at gene k, so the candidate gene itself was a flank and the 5th upstream gene was missed. Thesis p11: "five upstream genes". One-character fix (`<=` → `<`). Test: `tests/legacy/test_b1_upstream_window.py`. Approved by Zhaoqi Leng (D4). |
| 3 | Keep full contig names and match them exactly (B2) | `analyze_position.py:65-71`, `make_outputs.py` (`sequence_label()`, `extract_allele_sequence()`, `extract_region_seq()`) | Only for assemblies whose contig names contain `_` (e.g. RefSeq `NW_…`, `scaffold_12`); otherwise outputs, including file names, are identical | The contig name was cut to its last `_` field and then found with a substring test, so the wrong contig could be extracted. Test: `tests/legacy/test_b2_contig_names.py`. Approved by Zhaoqi Leng (D4). |
| 4 | Fix InterPro-stage protein extraction and input listing (P2-07..P2-09) | `load_clinker_csv.py` (`extract_aminoacid()`, `interpro_all_sequences()`, `interpro_annotation()`) | Only the InterPro stage: proteins that were lost are now annotated; candidates unchanged | Single-line AUGUSTUS protein sequences were dropped, empty records broke InterProScan, and non-FASTA files in the folder were passed to it. Worker count from `BALSEL_INTERPRO_WORKERS`. Test: `tests/legacy/test_p2_protein_extraction.py`. Found in the phase 2 run. |

The full bug log, with evidence for each change, is in `docs/phase2_test_run/bug_log.md`.

## Running

The pipeline needs Python ≥ 3.12 (PEP 701 f-string at `merge_region.py:207`). See
`scripts/run_test_10.sh` and `scripts/run_test_10.slurm` for the phase 2 test run.
