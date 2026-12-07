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

The full bug log, with evidence for each change, is in `docs/phase2_test_run/bug_log.md`.

## Running

The pipeline needs Python ≥ 3.12 (PEP 701 f-string at `merge_region.py:207`). See
`scripts/run_test_10.sh` and `scripts/run_test_10.slurm` for the phase 2 test run.
