#!/usr/bin/env python3
"""Check that the split reference annotation (speed-up, phase 4) gives the same files as one AUGUSTUS run
on the whole reference.

    python scripts/verify_augustus_split.py REFERENCE.fna SPECIES WORKDIR [--workers N]

REFERENCE.fna must have whole-file outputs next to it (<name>_AUGUSTUS.gff and .gff3, as written by the
pipeline). The per-sequence runs go to WORKDIR; the joined files are compared byte by byte with the
existing ones. Exit status 0 if both are identical.
"""
import argparse
import os
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from balsel import augustus, tools  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("reference")
    ap.add_argument("species")
    ap.add_argument("workdir")
    ap.add_argument("--workers", type=int, default=None)
    args = ap.parse_args()
    workers = tools.cpu_count(args.workers)
    t0 = time.time()
    parts = augustus.split_fasta(args.reference, args.workdir)
    jobs = [(fa, gff3) for gff3 in (False, True) for fa in parts]
    tools.parallel_map(lambda job: augustus.run_augustus(job[0], args.species, job[1]), jobs, workers)
    print(f"{len(parts)} sequences, {len(jobs)} AUGUSTUS runs, {workers} in parallel: {time.time() - t0:.0f} s")
    status = 0
    for gff3 in (False, True):
        joined = augustus.join_augustus_outputs([augustus.augustus_output_path(fa, gff3) for fa in parts], parts,
                                                args.reference)
        whole = augustus.augustus_output_path(args.reference, gff3, "_AUGUSTUS")
        with open(whole) as fh:
            expected = fh.read()
        out = os.path.join(args.workdir, os.path.basename(whole))
        with open(out, "w") as fh:
            fh.write(joined)
        same = joined == expected
        print(f"{os.path.basename(whole)}: {'IDENTICAL' if same else 'DIFFERENT'} (joined copy: {out})")
        if not same:
            status = 1
    return status


if __name__ == "__main__":
    sys.exit(main())
