"""Compare two pipeline output folders (<base_path>/<species>) file by file.

Text files are compared after replacing each run's own folder path with "<BASE>" (AUGUSTUS output and
BAM headers record paths). Excel files are compared as tables, BAM files by their records, InterProScan
TSV files without the date column and with rows sorted (InterProScan writes rows in a different order on
every run). HTML plots and logs are only checked for presence. The run folders of both runs are replaced
in both files, so a file copied from one run to the other still compares equal.

Usage:
    python scripts/compare_outputs.py OLD_DIR NEW_DIR [--old-path P] [--new-path P] [--out report.tsv]
"""

import argparse
import hashlib
import os
import sys

SKIP_DIRS = {".balsel", "logs"}
PRESENCE_ONLY = (".html", ".bai", ".fai")


def walk(root):
    """All files below a run folder, without the folders that differ between runs anyway.

    Args:
        root: the run folder.

    Returns:
        {path relative to root: full path}.
    """
    files = {}
    for d, dirs, names in os.walk(root):
        dirs[:] = [
            x
            for x in dirs
            if x not in SKIP_DIRS
            and not x.startswith("interpro_rerun_")
            and not x.endswith(".augustus_split")
            and not x.startswith(".samtools_sort_")
        ]
        for n in names:
            full = os.path.join(d, n)
            files[os.path.relpath(full, root)] = full
    return files


def norm_bytes(path, base_paths):
    """File content with every run folder path replaced by "<BASE>".

    Args:
        path: the file.
        base_paths: run folder paths to replace (longest first, so none is replaced in part).
    """
    with open(path, "rb") as fh:
        data = fh.read()
    for p in sorted(base_paths, key=len, reverse=True):  # longest first: no partial replacements
        if p:
            data = data.replace(p.encode(), b"<BASE>")
    return data


def compare_file(rel, old, new, old_paths, new_paths):
    """Compare one file of both runs in the way that suits its type.

    Args:
        rel: path relative to the run folder (decides the type).
        old: the file of the old run.
        new: the file of the new run.
        old_paths: folder paths of the old run.
        new_paths: folder paths of the new run.

    Returns:
        "same", "present", "same (row order differs)" or a text that starts with "DIFFERENT".
    """
    if rel.endswith(PRESENCE_ONLY):
        return "present"
    if rel.endswith(".xlsx"):
        import pandas as pd

        a, b = pd.read_excel(old), pd.read_excel(new)
        try:
            pd.testing.assert_frame_equal(a, b, check_dtype=False)
            return "same"
        except AssertionError:
            return f"DIFFERENT table ({len(a)} vs {len(b)} rows)"
    if rel.endswith(".bam"):
        import pysam

        a = hashlib.md5(pysam.view(old).encode()).hexdigest()
        b = hashlib.md5(pysam.view(new).encode()).hexdigest()
        return "same" if a == b else "DIFFERENT records"
    paths = old_paths + new_paths
    a, b = norm_bytes(old, paths), norm_bytes(new, paths)
    if rel.endswith(".tsv") and "interpro_annotation" in rel:

        def drop_date(data):
            """InterProScan TSV content without the date column (column 11).

            Args:
                data: the file content.
            """
            return b"\n".join(
                b"\t".join(f for i, f in enumerate(line.split(b"\t")) if i != 10)
                for line in data.splitlines()
            )

        a, b = drop_date(a), drop_date(b)
        if a != b and sorted(a.splitlines()) == sorted(b.splitlines()):
            return "same (row order differs)"
    return "same" if a == b else "DIFFERENT"


def main():
    """Compare the two folders given on the command line and print a summary.

    Returns:
        0 when all files are the same, else 1.
    """
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("old_dir")
    ap.add_argument("new_dir")
    ap.add_argument(
        "--old-path",
        action="append",
        default=[],
        help="folder path the old run was written to (if it was copied since); repeatable",
    )
    ap.add_argument("--new-path", action="append", default=[])
    ap.add_argument("--out", help="write one line per file (TSV)")
    args = ap.parse_args()
    old_paths = [os.path.abspath(args.old_dir)] + args.old_path
    new_paths = [os.path.abspath(args.new_dir)] + args.new_path
    old_files, new_files = walk(args.old_dir), walk(args.new_dir)
    rows = []
    for rel in sorted(set(old_files) | set(new_files)):
        if rel not in new_files:
            rows.append((rel, "ONLY IN OLD"))
        elif rel not in old_files:
            rows.append((rel, "ONLY IN NEW"))
        else:
            rows.append((rel, compare_file(rel, old_files[rel], new_files[rel], old_paths, new_paths)))
    counts = {}
    for _, status in rows:
        key = status.split(" (")[0]
        counts[key] = counts.get(key, 0) + 1
    if args.out:
        with open(args.out, "w") as fh:
            fh.write("file\tstatus\n")
            for rel, status in rows:
                fh.write(f"{rel}\t{status}\n")
    print("summary:", ", ".join(f"{k}: {v}" for k, v in sorted(counts.items())))
    for rel, status in rows:
        if status.split(" (")[0] not in ("same", "present"):
            print(f"{status}\t{rel}")
    return 0 if all(s.split(" (")[0] in ("same", "present") for _, s in rows) else 1


if __name__ == "__main__":
    sys.exit(main())
