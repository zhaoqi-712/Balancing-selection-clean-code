"""Download assemblies and the reference from NCBI, and align the assemblies to the reference.

Ported from legacy ``prepare_alignment.py``.
"""

from __future__ import annotations

import glob
import gzip
import os
import shlex
import shutil
import subprocess
import tempfile
import zipfile

from . import tools
from .log import get_logger

log = get_logger("download")


def read_assembly_list(path: str) -> list[str]:
    """Read an assembly list: one accession per line, empty lines skipped.

    Args:
        path: the text file.

    Returns:
        The accessions in file order.
    """
    with open(path) as fh:
        return [line.strip() for line in fh if line.strip()]


def download_genomes(assembly_list: str, assembly_dir: str) -> list[str]:
    """Download every accession of the list with NCBI datasets and keep its genomic FASTA.

    Each FASTA is saved as ``<accession>_<original file name>`` and its headers get the file prefix
    (``prefix_fasta_headers``).

    Args:
        assembly_list: text file with one accession per line.
        assembly_dir: output folder (created when missing).

    Returns:
        The accessions whose download failed or held no genomic FASTA.
    """
    os.makedirs(assembly_dir, exist_ok=True)
    tools.require("datasets")
    failed = []
    for acc in read_assembly_list(assembly_list):
        log.info("Downloading %s", acc)
        zip_path = os.path.join(assembly_dir, f"{acc}.zip")
        try:
            tools.run(
                [
                    "datasets",
                    "download",
                    "genome",
                    "accession",
                    acc,
                    "--filename",
                    zip_path,
                    "--no-progressbar",
                ]
            )
            with zipfile.ZipFile(zip_path) as zf:
                members = [m for m in zf.namelist() if "genomic.fna" in m]
                if not members:
                    log.warning("No genomic .fna file in the download of %s", acc)
                    failed.append(acc)
                for member in members:
                    target = os.path.join(assembly_dir, f"{acc}_{os.path.basename(member)}")
                    with zf.open(member) as src, open(target, "wb") as dst:
                        shutil.copyfileobj(src, dst)
                    prefix_fasta_headers(target)
        except subprocess.CalledProcessError:
            log.error("Download failed for %s", acc)
            failed.append(acc)
        finally:
            if os.path.exists(zip_path):
                os.remove(zip_path)
    return failed


def header_prefix(filepath: str) -> str:
    """Prefix added to every FASTA header of an assembly: the file name without "genomic.fna".

    Args:
        filepath: path of the assembly FASTA, e.g. ``.../GCA_000001.1_ASM1v1_genomic.fna``.

    Returns:
        The prefix, e.g. "GCA_000001.1_ASM1v1_" (the file name without its extension for other names).
    """
    filename = os.path.basename(filepath)
    if filename.endswith("genomic.fna"):
        return filename[: -len("genomic.fna")]
    return os.path.splitext(filename)[0]


def prefix_fasta_headers(filepath: str) -> None:
    """Put the file prefix (``header_prefix``) before every FASTA header, in place.

    This makes sequence names unique across assemblies in the BAM file. Safe to call twice: headers that
    already start with the prefix are left alone (the thesis code added the prefix again on every run).

    Args:
        filepath: the assembly FASTA to rewrite.
    """
    prefix = header_prefix(filepath)
    tmp = f"{filepath}.tmp"
    with open(filepath) as src, open(tmp, "w") as dst:
        for line in src:
            if line.startswith(">") and not line.startswith(">" + prefix):
                line = ">" + prefix + line[1:]
            dst.write(line)
    os.replace(tmp, filepath)
    log.info("Prefixed FASTA headers of %s with '%s'", os.path.basename(filepath), prefix)


def download_reference(reference: str, ref_dir: str) -> tuple[str, str]:
    """Download the reference genome FASTA and its GFF3 annotation from NCBI.

    Args:
        reference: RefSeq accession, e.g. "GCF_000002655.1".
        ref_dir: output folder; the files are ``<reference>_genomic.fna`` and ``<reference>_genomic.gff``.

    Returns:
        (FASTA path, GFF path).

    Raises:
        RuntimeError: the download has no FASTA or no GFF.
    """
    os.makedirs(ref_dir, exist_ok=True)
    tools.require("datasets")
    zip_path = os.path.join(ref_dir, f"{reference}.zip")
    fasta = os.path.join(ref_dir, f"{reference}_genomic.fna")
    gff = os.path.join(ref_dir, f"{reference}_genomic.gff")
    found_fasta = found_gff = False
    try:
        tools.run(
            [
                "datasets",
                "download",
                "genome",
                "accession",
                reference,
                "--filename",
                zip_path,
                "--include",
                "genome,gff3",
                "--no-progressbar",
            ]
        )
        with zipfile.ZipFile(zip_path) as zf:
            for member in zf.namelist():
                if member.endswith("genomic.fna"):
                    with zf.open(member) as src, open(fasta, "wb") as dst:
                        shutil.copyfileobj(src, dst)
                    found_fasta = True
                elif member.endswith("genomic.gff"):
                    with zf.open(member) as src, open(gff, "wb") as dst:
                        shutil.copyfileobj(src, dst)
                    found_gff = True
    finally:
        if os.path.exists(zip_path):
            os.remove(zip_path)
    if not (found_fasta and found_gff):
        raise RuntimeError(f"reference download of {reference} is missing the FASTA or the GFF")
    log.info("Reference saved: %s, %s", fasta, gff)
    return fasta, gff


def fasta_ids(fasta: str) -> set[str]:
    """Sequence IDs of a FASTA file (the first word of each header).

    Args:
        fasta: the FASTA file.

    Returns:
        The set of IDs.
    """
    ids = set()
    with open(fasta, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                ids.add(line[1:].split()[0] if line[1:].strip() else "")
    return ids


def gff_seq_ids(gff: str) -> set[str]:
    """Sequence IDs used in a GFF file (its first column).

    Args:
        gff: the GFF file.

    Returns:
        The set of IDs.
    """
    ids = set()
    with open(gff, encoding="utf-8-sig", errors="replace") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            ids.add(line.split("\t", 1)[0])
    return ids


def copy_reference(reference: str, fasta_in: str, gff_in: str, ref_dir: str) -> tuple[str, str]:
    """Use a local reference: copy the FASTA and GFF3 to the names a download would give.

    Stops when the GFF names no sequence of the FASTA (for example "chr1" against "NC_007194.1"); warns when
    only some GFF sequences are missing.

    Args:
        reference: short name used in the file names (``reference_genome`` setting).
        fasta_in: the local genome FASTA.
        gff_in: its local GFF3 annotation.
        ref_dir: output folder; the copies are ``<reference>_genomic.fna`` and ``<reference>_genomic.gff``.

    Returns:
        (FASTA path, GFF path) of the copies.
    """
    os.makedirs(ref_dir, exist_ok=True)
    fasta = os.path.join(ref_dir, f"{reference}_genomic.fna")
    gff = os.path.join(ref_dir, f"{reference}_genomic.gff")
    seqs_fasta, seqs_gff = fasta_ids(fasta_in), gff_seq_ids(gff_in)
    if not seqs_fasta:
        raise RuntimeError(f"reference_fasta {fasta_in} has no FASTA records")
    if not seqs_fasta & seqs_gff:
        raise RuntimeError(
            f"reference_gff {gff_in} names none of the sequences in reference_fasta {fasta_in} "
            f"(GFF: {', '.join(sorted(seqs_gff)[:3])}; FASTA: {', '.join(sorted(seqs_fasta)[:3])})"
        )
    missing = seqs_gff - seqs_fasta
    if missing:
        log.warning(
            "reference_gff: %d sequence IDs are not in reference_fasta (e.g. %s)",
            len(missing),
            sorted(missing)[0],
        )
    shutil.copyfile(fasta_in, fasta)
    shutil.copyfile(gff_in, gff)
    log.info("Local reference copied: %s, %s", fasta, gff)
    return fasta, gff


# --- local assemblies -------------------------------------------------------------------------------

LOCAL_FASTA_EXTENSIONS = (".fna", ".fa", ".fasta", ".fas")
LOCAL_ID_PREFIX = "LOC"


def local_fasta_files(folder: str) -> list[str]:
    """FASTA files in a folder (plain or .gz), sorted by name; each file is one assembly.

    Args:
        folder: the ``assembly_folder`` setting.

    Returns:
        Full paths of the files.
    """
    files = []
    for name in sorted(os.listdir(folder)):
        base = name[:-3] if name.endswith(".gz") else name
        if base.endswith(LOCAL_FASTA_EXTENSIONS) and os.path.isfile(os.path.join(folder, name)):
            files.append(os.path.join(folder, name))
    return files


def local_assembly_ids(n: int) -> list[str]:
    """IDs for local assemblies, shaped like NCBI accessions: ``LOC_000001.1``, ``LOC_000002.1``, ...

    The rest of the pipeline takes the assembly from the first two "_"-separated fields of a contig name, so it
    works unchanged, and no ID is the prefix of another.

    Args:
        n: number of assemblies.

    Returns:
        The IDs, in order.
    """
    return [f"{LOCAL_ID_PREFIX}_{i:06d}.1" for i in range(1, n + 1)]


def write_local_assembly_list(folder: str, list_path: str, table_path: str) -> list[tuple[str, str]]:
    """Number the FASTA files of a folder and write the assembly list of the run.

    The list file is rewritten only when its content changes, so its fingerprint stays the same between runs.

    Args:
        folder: the ``assembly_folder`` setting.
        list_path: assembly list to write (one ID per line).
        table_path: table to write with the columns assembly_id and file.

    Returns:
        [(ID, file path)] in file name order.
    """
    files = local_fasta_files(folder)
    if not files:
        raise RuntimeError(
            f"assembly_folder {folder} has no FASTA files ({', '.join(LOCAL_FASTA_EXTENSIONS)}, "
            "optionally .gz)"
        )
    pairs = list(zip(local_assembly_ids(len(files)), files, strict=True))
    os.makedirs(os.path.dirname(list_path), exist_ok=True)
    text = "".join(f"{acc}\n" for acc, _ in pairs)
    if not os.path.exists(list_path) or _read_text(list_path) != text:
        with open(list_path, "w") as fh:
            fh.write(text)
    with open(table_path, "w") as fh:
        fh.write("assembly_id\tfile\n")
        fh.writelines(f"{acc}\t{os.path.basename(path)}\n" for acc, path in pairs)
    return pairs


def _read_text(path: str) -> str:
    """Whole content of a text file.

    Args:
        path: the file.
    """
    with open(path, encoding="utf-8") as fh:
        return fh.read()


def copy_local_assemblies(folder: str, assembly_dir: str) -> list[str]:
    """Copy the FASTA files of a folder to ``<assembly_dir>/<ID>_genomic.fna`` and prefix their headers.

    .gz files are unzipped; the headers get the same prefix as for a download (``prefix_fasta_headers``).

    Args:
        folder: the ``assembly_folder`` setting.
        assembly_dir: output folder.

    Returns:
        The IDs, in file name order.
    """
    os.makedirs(assembly_dir, exist_ok=True)
    files = local_fasta_files(folder)
    ids = local_assembly_ids(len(files))
    for acc, path in zip(ids, files, strict=True):
        target = os.path.join(assembly_dir, f"{acc}_genomic.fna")
        opener = gzip.open if path.endswith(".gz") else open
        with opener(path, "rb") as src, open(target, "wb") as dst:
            shutil.copyfileobj(src, dst)
        prefix_fasta_headers(target)
        log.info("Local assembly %s = %s", acc, os.path.basename(path))
    return ids


def assembly_files(assembly_list: str, assembly_dir: str) -> list[str]:
    """FASTA files (.fna, .fa) in ``assembly_dir`` whose name contains an accession of the list.

    Args:
        assembly_list: text file with one accession per line.
        assembly_dir: folder with the downloaded or copied assemblies.

    Returns:
        The file paths, sorted.
    """
    names = read_assembly_list(assembly_list)
    all_files = sorted(
        glob.glob(os.path.join(assembly_dir, "*.fna")) + glob.glob(os.path.join(assembly_dir, "*.fa"))
    )
    return [f for f in all_files if any(name in os.path.basename(f) for name in names)]


def align_assemblies(
    assembly_list: str,
    ref_assembly: str,
    assembly_dir: str,
    bam: str,
    preset: str = "asm5",
    threads: int | None = None,
) -> str:
    """Align all assemblies to the reference: ``minimap2 -ax <preset> --secondary=no | samtools sort``, then index.

    Sorts into ``<bam>.part`` with a fresh temporary folder and renames the file only after ``samtools
    quickcheck`` passes; leftovers of interrupted runs are removed first.

    Args:
        assembly_list: text file with one accession per line.
        ref_assembly: reference genome FASTA.
        assembly_dir: folder with the assembly FASTA files.
        bam: output BAM file (sorted, indexed).
        preset: minimap2 preset (``alignment.minimap2_preset``).
        threads: minimap2 threads; None for the minimap2 default.

    Returns:
        ``bam``.
    """
    tools.require("minimap2", "samtools")
    os.makedirs(os.path.dirname(bam), exist_ok=True)
    files = assembly_files(assembly_list, assembly_dir)
    if not files:
        raise RuntimeError(f"no assembly FASTA files found in {assembly_dir}")
    log.info("Aligning %d assemblies to %s", len(files), ref_assembly)
    thread_opt = f"-t {int(threads)} " if threads else ""
    # samtools sort writes temporary chunks named <prefix>.tmp.NNNN.bam. With the default prefix (the
    # output name), chunks left by an interrupted run make a new sort fail to write its own chunks while
    # still exiting with status 0, and records are lost (seen on Pegasus, 2026-12-08). So every run sorts
    # with a fresh temporary folder and writes to <bam>.part, which is renamed only after success.
    out_dir = os.path.dirname(bam)
    part = f"{bam}.part"
    # leftovers of interrupted runs: old-style sort chunks, temporary folders and partial BAMs
    stale = glob.glob(f"{glob.escape(bam)}.tmp.*.bam") + glob.glob(
        os.path.join(glob.escape(out_dir), ".samtools_sort_*")
    )
    stale += [part] if os.path.exists(part) else []
    for path in stale:
        log.warning("Removing leftover of an interrupted alignment: %s", path)
        if os.path.isdir(path):
            shutil.rmtree(path)
        else:
            os.remove(path)
    tmp_dir = tempfile.mkdtemp(prefix=".samtools_sort_", dir=out_dir)
    q = shlex.quote
    cmd = (
        f"minimap2 -ax {preset} --secondary=no {thread_opt}{q(ref_assembly)} {' '.join(q(f) for f in files)} "
        f"| samtools view -bS - | samtools sort -T {q(os.path.join(tmp_dir, 'chunk'))} -o {q(part)}"
    )
    try:
        tools.run(["bash", "-o", "pipefail", "-c", cmd])
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)
    tools.run(["samtools", "quickcheck", "-v", part])  # fails on a truncated or unreadable BAM
    os.replace(part, bam)
    tools.run(["samtools", "index", bam])
    log.info("Alignment written to %s", bam)
    return bam
