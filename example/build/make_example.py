"""Build the balsel example data set from NCBI.

The example is a window of the Aspergillus fumigatus Af293 reference around the MAT1-2 locus and the
homologous region of 11 GenBank assemblies. Run from the repository root, with the balsel-legacy
environment active (it provides NCBI datasets, minimap2 and pysam):

    python example/build/make_example.py

The script downloads the reference and the assemblies with NCBI `datasets` into example/build/downloads/
(about 360 MB), writes example/reference/ref.fna, example/reference/ref.gff and example/assemblies/*.fna,
compares each written file with example/build/expected_sha256.txt and then deletes the downloads
(keep them with --keep-downloads; a second run reuses them).
"""

import argparse
import collections
import hashlib
import os
import shutil
import subprocess
import sys
import zipfile

import pysam

# ---- what the example contains --------------------------------------------------------------------
REFERENCE = "GCF_000002655.1"  # A. fumigatus Af293, RefSeq
ASSEMBLIES = [  # 10 strains of the phase 2 test set + GenBank Af293
    "GCA_000002655.1",
    "GCA_028752175.1",
    "GCA_028752205.1",
    "GCA_040126065.1",
    "GCA_040142845.1",
    "GCA_040142885.1",
    "GCA_040142945.1",
    "GCA_040142975.1",
    "GCA_051225625.1",
    "GCA_058970245.1",
    "GCA_058972525.1",
]
SEQ = "NC_007196.1"  # chromosome 3
LOCUS_START, LOCUS_END = 1523105, 1525609  # MAT1-2 locus (AFUA_3G06160 / AFUA_3G06170)
PAD = 150_000  # window = locus +/- PAD, widened so that no gene is cut,
MARGIN = 1_000  # plus MARGIN bp on both sides
FLANK = 20_000  # assembly piece = span of the minimap2 hits +/- FLANK
LINE = 80  # FASTA line width

HERE = os.path.dirname(os.path.abspath(__file__))
EXAMPLE = os.path.dirname(HERE)


def download(acc, include, folder):
    """Download one accession with NCBI datasets; an earlier download is reused.

    Args:
        acc: the accession.
        include: datasets ``--include`` value, "genome", "gff3" or both, comma-separated.
        folder: download folder; the files go to ``<folder>/<acc>/``.

    Returns:
        {suffix ("genomic.fna" or "genomic.gff"): path} of the extracted files.
    """
    target = os.path.join(folder, acc)
    wanted = {"genome": "genomic.fna", "gff3": "genomic.gff"}
    paths = {wanted[k]: os.path.join(target, f"{acc}_{wanted[k]}") for k in include.split(",")}
    if all(os.path.exists(p) for p in paths.values()):
        return paths
    os.makedirs(target, exist_ok=True)
    zip_path = os.path.join(target, f"{acc}.zip")
    print(f"downloading {acc} ({include})", flush=True)
    subprocess.run(
        [
            "datasets",
            "download",
            "genome",
            "accession",
            acc,
            "--include",
            include,
            "--filename",
            zip_path,
            "--no-progressbar",
        ],
        check=True,
    )
    with zipfile.ZipFile(zip_path) as zf:
        for member in zf.namelist():
            for suffix, path in paths.items():
                if member.endswith(suffix):
                    with zf.open(member) as src, open(path, "wb") as dst:
                        shutil.copyfileobj(src, dst)
    os.remove(zip_path)
    missing = [p for p in paths.values() if not os.path.exists(p)]
    if missing:
        sys.exit(f"download of {acc} is missing {missing}")
    return paths


def write_fasta(path, header, seq):
    """Write one FASTA record with lines of ``LINE`` bases.

    Args:
        path: output file.
        header: the header line, without ">".
        seq: the sequence.
    """
    with open(path, "w") as fh:
        fh.write(f">{header}\n")
        fh.writelines(seq[i : i + LINE] + "\n" for i in range(0, len(seq), LINE))


def build_reference(ref_fa, ref_gff, out):
    """Cut the reference window and the GFF3 features that lie fully inside it.

    The window is the MAT1-2 locus +/- PAD, widened so that no gene is cut, plus MARGIN on both sides.

    Args:
        ref_fa: reference genome FASTA.
        ref_gff: reference GFF3.
        out: example folder; the files go to ``<out>/reference/``.

    Returns:
        Path of the window FASTA.
    """
    start, end = LOCUS_START - PAD, LOCUS_END + PAD
    with open(ref_gff) as fh:
        rows = [line.rstrip("\n").split("\t") for line in fh if not line.startswith("#") and line.strip()]
    for r in rows:  # widen the window so that no gene is cut
        if r[0] == SEQ and r[2] == "gene":
            s, e = int(r[3]), int(r[4])
            if s < start <= e:
                start = s
            if s <= end < e:
                end = e
    start, end = start - MARGIN, end + MARGIN
    name = f"{SEQ}_{start}_{end}"
    seq = pysam.FastaFile(ref_fa).fetch(SEQ, start - 1, end)
    os.makedirs(os.path.join(out, "reference"), exist_ok=True)
    fasta = os.path.join(out, "reference", "ref.fna")
    write_fasta(fasta, f"{name} Aspergillus fumigatus Af293 {SEQ}:{start}-{end} ({REFERENCE})", seq)
    n = 0
    with open(os.path.join(out, "reference", "ref.gff"), "w") as fh:
        fh.write("##gff-version 3\n")
        fh.write(f"##sequence-region {name} 1 {end - start + 1}\n")
        for r in rows:
            if r[0] == SEQ and r[2] != "region" and int(r[3]) >= start and int(r[4]) <= end:
                r2 = list(r)
                r2[0], r2[3], r2[4] = name, str(int(r[3]) - start + 1), str(int(r[4]) - start + 1)
                fh.write("\t".join(r2) + "\n")
                n += 1
    print(f"reference window {SEQ}:{start}-{end}, {end - start + 1} bp, {n} GFF features")
    return fasta


def build_assembly(acc, asm_fa, ref_window, out, threads):
    """Cut the region of one assembly that matches the reference window.

    The contig with the most minimap2 matches is used, from its first to its last hit, +/- FLANK.

    Args:
        acc: the assembly accession.
        asm_fa: the assembly FASTA.
        ref_window: FASTA of the reference window (``build_reference``).
        out: example folder; the file goes to ``<out>/assemblies/<acc>.fna``.
        threads: minimap2 threads.
    """
    paf = subprocess.run(
        ["minimap2", "-x", "asm5", "--secondary=no", "-t", str(threads), asm_fa, ref_window],
        capture_output=True,
        text=True,
        check=True,
    ).stdout
    per = collections.defaultdict(list)
    for line in paf.splitlines():
        c = line.split("\t")
        per[c[5]].append((int(c[7]), int(c[8]), int(c[9]), int(c[6])))  # tstart, tend, matches, tlen
    if not per:
        sys.exit(f"{acc}: no minimap2 hit on the reference window")
    contig = max(per, key=lambda k: sum(h[2] for h in per[k]))  # contig with the most matches
    hits = per[contig]
    s = max(0, min(h[0] for h in hits) - FLANK)
    e = min(hits[0][3], max(h[1] for h in hits) + FLANK)
    seq = pysam.FastaFile(asm_fa).fetch(contig, s, e)
    os.makedirs(os.path.join(out, "assemblies"), exist_ok=True)
    write_fasta(
        os.path.join(out, "assemblies", f"{acc}.fna"),
        f"{acc}_{contig}_{s + 1}_{e} {acc} {contig}:{s + 1}-{e}",
        seq,
    )
    other = sum(sum(h[2] for h in v) for k, v in per.items() if k != contig)
    print(
        f"{acc} {contig}:{s + 1}-{e}, {len(seq)} bp; matches on this contig {sum(h[2] for h in hits)}, "
        f"on other contigs {other}"
    )


def output_files(out):
    """The example files: [(relative path, full path)].

    Args:
        out: example folder.
    """
    files = ["reference/ref.fna", "reference/ref.gff"] + [f"assemblies/{a}.fna" for a in ASSEMBLIES]
    return [(f, os.path.join(out, f)) for f in files]


def sha256(path):
    """SHA-256 of a file's content.

    Args:
        path: the file.
    """
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def check(out, expected_file, write):
    """Compare the example files with their expected SHA-256, or write the expected values.

    Args:
        out: example folder.
        expected_file: the file with the expected values (``expected_sha256.txt``).
        write: write the current values to ``expected_file`` instead of comparing.

    Returns:
        True when all files match (always True with ``write``).
    """
    actual = {rel: sha256(path) for rel, path in output_files(out)}
    if write:
        with open(expected_file, "w") as fh:
            fh.writelines(f"{h}  {rel}\n" for rel, h in actual.items())
        print(f"wrote {expected_file}")
        return True
    with open(expected_file) as fh:
        expected = dict(reversed(line.split()) for line in fh if line.strip())
    ok = True
    for rel, h in actual.items():
        good = expected.get(rel) == h
        ok &= good
        print(f"{'OK      ' if good else 'MISMATCH'} {rel}")
    print("all files match" if ok else "some files differ from expected_sha256.txt")
    return ok


def main():
    """Build the example data set from NCBI downloads and check it against the expected SHA-256 values."""
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", default=EXAMPLE, help="example folder to write to (default: %(default)s)")
    ap.add_argument(
        "--downloads",
        default=os.path.join(HERE, "downloads"),
        help="folder for the NCBI downloads (default: %(default)s)",
    )
    ap.add_argument("--keep-downloads", action="store_true", help="do not delete the downloads at the end")
    ap.add_argument("--threads", type=int, default=2, help="minimap2 threads (default: %(default)s)")
    ap.add_argument(
        "--write-expected",
        action="store_true",
        help="(maintainers) write expected_sha256.txt from this build instead of checking",
    )
    args = ap.parse_args()

    ref = download(REFERENCE, "genome,gff3", args.downloads)
    window = build_reference(ref["genomic.fna"], ref["genomic.gff"], args.out)
    for acc in ASSEMBLIES:
        asm = download(acc, "genome", args.downloads)
        build_assembly(acc, asm["genomic.fna"], window, args.out, args.threads)
    ok = check(args.out, os.path.join(HERE, "expected_sha256.txt"), args.write_expected)
    if not args.keep_downloads:
        shutil.rmtree(args.downloads, ignore_errors=True)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
