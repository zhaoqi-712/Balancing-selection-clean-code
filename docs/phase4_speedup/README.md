# Speed-up (phase 4)

Requested by Eric on 2026-12-08 after the other-species test showed that run
time grows with the number of candidate regions (724 regions in *N. crassa*
would not finish within the 24 h job limit). Rule: no change to the logic or
to any result.

The version before this work is kept on branch `backup-pre-speedup`
(commit f68ba0a). Every changed function says "Speed-up (phase 4)" in its
docstring or comment.

## Where the time went (8 CPUs requested, mostly 1 used)

| step | *A. fumigatus* (31 regions) s | *C. parasitica* (37 regions) s | cause |
|---|---|---|---|
| annotate_reference | 2696 | 3513 | AUGUSTUS on the whole reference, single-threaded |
| sequences | 1300 | 1555 | about 15 AUGUSTUS runs per region, one after another |
| interpro_sequences | 297 | 1224 | the same |
| clinker_plots + clinker_data | 1024 | 1415 | one clinker run per region, one after another |
| interpro | 804 | 1052 | InterProScan (already 4 in parallel) |
| depth | 231 | 412 | per gene, a scan of the whole depth table of its sequence |

## Changes

| # | where | change | why the output is the same |
|---|---|---|---|
| 1 | `augustus.annotate_reference_split` (`augustus.split_reference`, **off by default**) | the reference is split into one FASTA per sequence; GFF and GFF3 runs of all parts run in parallel; the outputs are joined | **Not the same.** On *A. fumigatus* (job 139026903) the genes, coordinates and IDs were identical and the split took 825 s instead of 2696 s, but the posterior scores (GFF column 6) differed from the second sequence on: AUGUSTUS samples them, and its random state runs on across the sequences of one run. The scores are written to `gene_info` in the final candidates table, so the option is off by default (plan agreed with Eric: drop item 1 if not identical) |
| 2 | `augustus.annotate_directory` | the `.fa` files of `sequences` and `interpro_sequences` are annotated in parallel | every file is an independent AUGUSTUS run writing its own output; the random draws happen before, in the original order |
| 3 | `clinker.run_clinker` | regions run in parallel, each clinker with `-j 1` | regions are independent; clinker keeps the order of its alignments (`Pool.starmap`) for any number of processes |
| 4 | `depth.average_depth` | prefix sums of the depth per sequence and binary search for each gene | depths are integers, so sums are exact and the means are the same floating-point numbers; falls back to the old computation for non-integer depths or repeated positions |
| 5 | `depth.filter_positions_in_regions` | binary search for the region of a position | the regions come from `bedtools merge` and do not overlap (checked), so at most one region can contain a position |
| 6 | `threads` setting | number of parallel processes; default = `SLURM_CPUS_PER_TASK` or all CPUs | not part of any step fingerprint |

Unchanged: the algorithm, every threshold, the order of random draws,
InterProScan (memory-bound; 4 workers × 15 GB).

## Tests

- `tests/unit`: 106 pass, including new equivalence tests for 1 (layout only), 4 and 5.
- `tests/e2e`: the full pipeline with parallel AUGUSTUS and clinker matches
  the thesis code file by file (2 min on 4 CPUs).

## Pegasus check

(to be filled in: split AUGUSTUS vs whole-file outputs; full runs of
*A. fumigatus* and *C. parasitica* compared file by file with the earlier runs;
times per step)
