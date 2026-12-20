"""Illumina reads as input (test branch): per-sample read QC, mapping, copy states and their sum.

With ``input_type: reads`` the samples are short-read sequencing runs instead of assemblies. Each sample is
trimmed (fastp), mapped on its own to the reference (bwa-mem2 or minimap2 -ax sr), duplicates are marked, and
the depth per base is taken with mosdepth. The depth is compared with the sample's own median depth D (no
scaling between samples): at a base with depth d the sample carries

    k = round(d / D x ploidy), capped at ploidy

copies that align to the reference (haploid: 0 or 1; diploid: 0, 1 = heterozygous, or 2). The sum of k over
all kept samples is written in the format of ``bedtools genomecov -d``, so the depth window and the candidate
genes of ``depth``/``merge`` work unchanged; N is then the number of kept samples x ploidy (copies).

The run stops at the candidate genes and regions; flank checks, allele groups, clinker and InterPro are not
done in this mode.
"""

from __future__ import annotations

import csv
import gzip
import json
import math
import os
import shlex
import subprocess
from dataclasses import dataclass

import numpy as np

from . import tools
from .log import get_logger

log = get_logger("reads")

SAMPLE_COLUMNS = ("sample", "r1", "r2")


# --- samples and paths ----------------------------------------------------------------------------------


@dataclass(frozen=True)
class Sample:
    """One sequencing sample: its ID and read files (``r2`` is None for single-end reads)."""

    name: str
    r1: str
    r2: str | None


def read_samples(path: str) -> list[Sample]:
    """Read the sample table: tab-separated, header ``sample r1 r2``; r2 may be empty (single-end).

    Relative read paths are taken relative to the table's folder.

    Args:
        path: the sample table.

    Returns:
        The samples in file order.

    Raises:
        ValueError: a column is missing, a sample ID is repeated or not a plain name, or a read file is missing.
    """
    base = os.path.dirname(os.path.abspath(path))
    samples, seen = [], set()
    with open(path, encoding="utf-8") as fh:
        rows = [line for line in fh if line.strip() and not line.startswith("#")]
    reader = csv.DictReader(rows, delimiter="\t")
    missing = [c for c in ("sample", "r1") if c not in (reader.fieldnames or [])]
    if missing:
        raise ValueError(f"{path}: missing column(s) {', '.join(missing)}; need sample, r1 and optional r2")
    for row in reader:
        name = (row.get("sample") or "").strip()
        if not name or not all(ch.isalnum() or ch in "._-" for ch in name):
            raise ValueError(f"{path}: sample ID '{name}' must be letters, digits, '.', '_' or '-'")
        if name in seen:
            raise ValueError(f"{path}: sample '{name}' is listed twice")
        seen.add(name)
        files = []
        for key in ("r1", "r2"):
            value = (row.get(key) or "").strip()
            if not value:
                files.append(None)
                continue
            value = value if os.path.isabs(value) else os.path.join(base, value)
            if not os.path.isfile(value):
                raise ValueError(f"{path}: sample '{name}': read file not found: {value}")
            files.append(value)
        if files[0] is None:
            raise ValueError(f"{path}: sample '{name}' has no r1 file")
        samples.append(Sample(name, files[0], files[1]))
    if not samples:
        raise ValueError(f"{path}: no samples")
    return samples


@dataclass(frozen=True)
class ReadsPaths:
    """File locations of the reads mode, below ``<main>/reads/``."""

    root: str
    qc_dir: str
    bam_dir: str
    coverage_dir: str
    bwa_index: str
    sample_qc: str
    kept_samples: str
    candidate_genes: str
    candidate_regions: str
    sample_calls: str
    sample_call_counts: str

    @classmethod
    def from_main(cls, main: str, species: str) -> ReadsPaths:
        """Paths of the reads mode of a run.

        Args:
            main: the run folder, ``<base_path>/<species>``.
            species: the species name (used in result file names).
        """
        root = os.path.join(main, "reads")
        results = os.path.join(main, "results")
        return cls(
            root=root,
            qc_dir=f"{root}/qc",
            bam_dir=f"{root}/alignment",
            coverage_dir=f"{root}/coverage",
            bwa_index=f"{root}/index/reference",
            sample_qc=f"{root}/sample_qc.tsv",
            kept_samples=f"{root}/kept_samples.txt",
            candidate_genes=f"{results}/{species}_reads_candidate_genes.tsv",
            candidate_regions=f"{results}/{species}_reads_candidate_regions.tsv",
            sample_calls=f"{results}/{species}_reads_sample_calls.tsv",
            sample_call_counts=f"{results}/{species}_reads_call_counts.tsv",
        )

    def trimmed(self, sample: str) -> tuple[str, str]:
        """Trimmed read files of a sample (R1, R2).

        Args:
            sample: the sample ID.
        """
        return f"{self.qc_dir}/{sample}_R1.fastq.gz", f"{self.qc_dir}/{sample}_R2.fastq.gz"

    def bam(self, sample: str) -> str:
        """Duplicate-marked, sorted BAM of a sample.

        Args:
            sample: the sample ID.
        """
        return f"{self.bam_dir}/{sample}.markdup.bam"

    def states(self, sample: str) -> str:
        """Per-base depth and copy state of a sample (BED, gzip): seq, start, end, depth, copies.

        Args:
            sample: the sample ID.
        """
        return f"{self.coverage_dir}/{sample}.states.bed.gz"


# --- step reads_qc ---------------------------------------------------------------------------------------


def run_fastp(sample: Sample, paths: ReadsPaths, threads: int, extra_args: list[str]) -> dict:
    """Trim adapters and low-quality bases of one sample with fastp.

    Args:
        sample: the sample.
        paths: reads-mode paths (output files ``ReadsPaths.trimmed``, plus a JSON and HTML report).
        threads: fastp worker threads.
        extra_args: extra fastp options, e.g. ["--length_required", "50"].

    Returns:
        fastp's summary: reads and bases before and after filtering, Q30 rate, duplication rate.
    """
    tools.require("fastp")
    os.makedirs(paths.qc_dir, exist_ok=True)
    out1, out2 = paths.trimmed(sample.name)
    report = f"{paths.qc_dir}/{sample.name}.fastp.json"
    cmd = ["fastp", "-i", sample.r1, "-o", out1, "-w", str(threads), "-j", report]
    cmd += ["-h", f"{paths.qc_dir}/{sample.name}.fastp.html"]
    if sample.r2:
        cmd += ["-I", sample.r2, "-O", out2, "--detect_adapter_for_pe"]
    tools.run(cmd + list(extra_args), capture_stderr=True)
    with open(report, encoding="utf-8") as fh:
        data = json.load(fh)
    summary = data["summary"]
    return {
        "reads_before": summary["before_filtering"]["total_reads"],
        "reads_after": summary["after_filtering"]["total_reads"],
        "bases_after": summary["after_filtering"]["total_bases"],
        "q30_rate_after": summary["after_filtering"]["q30_rate"],
        "duplication_rate": data.get("duplication", {}).get("rate", float("nan")),
    }


def qc_inputs(sample: Sample, paths: ReadsPaths, trimmed: bool) -> tuple[str, str | None]:
    """Read files that go into the mapping: the trimmed files, or the raw files when fastp is off.

    Args:
        sample: the sample.
        paths: reads-mode paths.
        trimmed: whether step reads_qc ran fastp (``reads.fastp``).
    """
    if not trimmed:
        return sample.r1, sample.r2
    out1, out2 = paths.trimmed(sample.name)
    return out1, (out2 if sample.r2 else None)


# --- step reads_map --------------------------------------------------------------------------------------


def index_reference(reference: str, paths: ReadsPaths, aligner: str) -> None:
    """Build the bwa-mem2 index of the reference (minimap2 needs none).

    Args:
        reference: reference FASTA.
        paths: reads-mode paths (``bwa_index`` is the index prefix).
        aligner: "bwa-mem2" or "minimap2".
    """
    if aligner != "bwa-mem2":
        return
    tools.require("bwa-mem2")
    os.makedirs(os.path.dirname(paths.bwa_index), exist_ok=True)
    tools.run(["bwa-mem2", "index", "-p", paths.bwa_index, reference], capture_stderr=True)


def map_sample(
    sample: str,
    reads: tuple[str, str | None],
    reference: str,
    paths: ReadsPaths,
    aligner: str,
    threads: int,
    mark_duplicates: bool,
) -> str:
    """Map one sample to the reference, sort, mark duplicates and index the BAM.

    The pipe is aligner | samtools fixmate -m | samtools sort | samtools markdup; with ``mark_duplicates``
    off, markdup is left out.

    Args:
        sample: the sample ID (also the read group).
        reads: (R1, R2 or None).
        reference: reference FASTA.
        paths: reads-mode paths (output ``ReadsPaths.bam``).
        aligner: "bwa-mem2" or "minimap2" (``-ax sr``).
        threads: threads for the aligner and samtools.
        mark_duplicates: run samtools markdup (duplicates are then not counted by mosdepth).

    Returns:
        The BAM path.
    """
    tools.require("samtools", aligner)
    os.makedirs(paths.bam_dir, exist_ok=True)
    rg = f"@RG\\tID:{sample}\\tSM:{sample}\\tPL:ILLUMINA"
    files = [f for f in reads if f]
    if aligner == "bwa-mem2":
        align = ["bwa-mem2", "mem", "-t", str(threads), "-R", rg, paths.bwa_index, *files]
    elif aligner == "minimap2":
        align = ["minimap2", "-ax", "sr", "-t", str(threads), "-R", rg, reference, *files]
    else:
        raise ValueError(f"reads.aligner must be bwa-mem2 or minimap2, not {aligner}")
    out = paths.bam(sample)
    tmp = f"{paths.bam_dir}/{sample}.tmp"
    quoted = " ".join(_quote(a) for a in align)
    t = str(threads)
    pipe = f"{quoted} 2> {_quote(tmp)}.align.log | samtools fixmate -m -@ {t} - - | samtools sort -@ {t} -T {_quote(tmp)} -"
    if mark_duplicates:
        pipe += f" | samtools markdup -@ {t} -s -f {_quote(tmp)}.markdup.txt - {_quote(out)}"
    else:
        pipe += f" -o {_quote(out)}"
    tools.run(["bash", "-c", f"set -o pipefail; {pipe}"], capture_stderr=True)
    tools.run(["samtools", "index", out])
    return out


def _quote(text: str) -> str:
    """Quote one argument for the shell.

    Args:
        text: the argument.
    """
    return shlex.quote(str(text))


def mapping_stats(bam: str) -> dict:
    """Reads and mapped reads of a BAM (primary alignments only, from ``samtools flagstat``).

    Args:
        bam: the BAM file.

    Returns:
        {"primary_reads", "primary_mapped", "mapped_fraction"}.
    """
    out = subprocess.run(
        ["samtools", "flagstat", "-O", "json", bam], capture_output=True, text=True, check=True
    )
    stats = json.loads(out.stdout)["QC-passed reads"]
    total = stats.get("primary", stats["total"])
    mapped = stats.get("primary mapped", stats["mapped"])
    return {
        "primary_reads": total,
        "primary_mapped": mapped,
        "mapped_fraction": mapped / total if total else 0.0,
    }


# --- step reads_coverage ---------------------------------------------------------------------------------


def run_mosdepth(bam: str, prefix: str, min_mapq: int, threads: int) -> str:
    """Depth per base of a BAM with mosdepth (duplicates, secondary and failed reads are not counted).

    Args:
        bam: the BAM file.
        prefix: output prefix; writes ``<prefix>.per-base.bed.gz`` and ``<prefix>.mosdepth.global.dist.txt``.
        min_mapq: reads with a lower mapping quality are not counted.
        threads: decompression threads.

    Returns:
        The per-base BED file.
    """
    tools.require("mosdepth")
    os.makedirs(os.path.dirname(prefix), exist_ok=True)
    tools.run(["mosdepth", "-t", str(threads), "-Q", str(min_mapq), prefix, bam], capture_stderr=True)
    return f"{prefix}.per-base.bed.gz"


def median_depth(per_base_bed: str) -> float:
    """Median depth over all reference bases, from a mosdepth per-base BED.

    Args:
        per_base_bed: seq, start, end, depth (gzip).
    """
    counts: dict[int, int] = {}
    with gzip.open(per_base_bed, "rt") as fh:
        for line in fh:
            seq, start, end, depth = line.split("\t")
            d = int(depth)
            counts[d] = counts.get(d, 0) + int(end) - int(start)
    total = sum(counts.values())
    if not total:
        return 0.0
    seen = 0
    for d in sorted(counts):
        seen += counts[d]
        if seen * 2 >= total:
            return float(d)
    return 0.0


def copies(depth: int, median: float, ploidy: int) -> int:
    """Copies that align to the reference at a base: round(depth / median x ploidy), capped at ploidy.

    Args:
        depth: the read depth at the base.
        median: the sample's median depth.
        ploidy: 1 or 2.
    """
    if median <= 0:
        return 0
    return min(ploidy, int(math.floor(depth / median * ploidy + 0.5)))


def write_states(
    per_base_bed: str, states_out: str, median: float, ploidy: int, max_deviation: float
) -> dict:
    """Add the copy state to every interval of a mosdepth per-base BED.

    A base is "ambiguous" when its depth lies far from every copy number: |depth / median x ploidy - k| above
    ``max_deviation`` (below ploidy copies; a higher depth, e.g. a duplication, is not ambiguous).

    Args:
        per_base_bed: mosdepth per-base BED (gzip).
        states_out: output BED (gzip): seq, start, end, depth, copies.
        median: the sample's median depth.
        ploidy: 1 or 2.
        max_deviation: ``reads.max_copy_deviation``.

    Returns:
        Bases per copy number ({0: n, 1: n, ...}) and "ambiguous".
    """
    stats = dict.fromkeys(range(ploidy + 1), 0)
    stats["ambiguous"] = 0
    with gzip.open(per_base_bed, "rt") as fin, gzip.open(states_out, "wt", compresslevel=3) as fout:
        for line in fin:
            seq, start, end, depth = line.rstrip("\n").split("\t")
            d = int(depth)
            k = copies(d, median, ploidy)
            length = int(end) - int(start)
            stats[k] += length
            scaled = d / median * ploidy if median > 0 else 0.0
            if scaled < ploidy and abs(scaled - k) > max_deviation:
                stats["ambiguous"] += length
            fout.write(f"{seq}\t{start}\t{end}\t{d}\t{k}\n")
    return stats


def read_state_intervals(states_file: str):
    """Iterate over the intervals of a states BED: (seq, start, end, depth, copies), 0-based half-open.

    Args:
        states_file: output of ``write_states``.
    """
    with gzip.open(states_file, "rt") as fh:
        for line in fh:
            seq, start, end, depth, k = line.rstrip("\n").split("\t")
            yield seq, int(start), int(end), int(depth), int(k)


def write_sample_qc(rows: list[dict], path: str) -> None:
    """Write the per-sample QC table (one row per sample, TSV).

    Args:
        rows: one dict per sample; the keys of the first row are the columns.
        path: output file.
    """
    os.makedirs(os.path.dirname(path), exist_ok=True)
    columns: list[str] = []
    for row in rows:
        columns += [k for k in row if k not in columns]
    with open(path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, columns, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: _fmt(row.get(k, "")) for k in columns})


def _fmt(value) -> str:
    """A table value as text (floats with 4 decimals).

    Args:
        value: the value.
    """
    if isinstance(value, float):
        return f"{value:.4f}"
    return str(value)


def keep_sample(row: dict, min_median_depth: float, min_mapped_fraction: float) -> str:
    """Why a sample is left out of N, or "" when it is kept.

    Args:
        row: the sample's QC row (``median_depth``, ``mapped_fraction``).
        min_median_depth: ``reads.min_median_depth``.
        min_mapped_fraction: ``reads.min_mapped_fraction``.
    """
    if row["median_depth"] < min_median_depth:
        return f"median depth {row['median_depth']:.1f} < {min_median_depth}"
    if row["mapped_fraction"] < min_mapped_fraction:
        return f"mapped fraction {row['mapped_fraction']:.3f} < {min_mapped_fraction}"
    return ""


# --- step reads_presence ---------------------------------------------------------------------------------


def read_fai(fai: str) -> dict[str, int]:
    """Sequence lengths of a FASTA index, in file order.

    Args:
        fai: the ``.fai`` file.
    """
    lengths = {}
    with open(fai, encoding="utf-8") as fh:
        for line in fh:
            parts = line.split("\t")
            lengths[parts[0]] = int(parts[1])
    return lengths


def sum_copies(states_files: list[str], lengths: dict[str, int]) -> dict[str, np.ndarray]:
    """Sum the copy states of all samples per reference base.

    Args:
        states_files: one states BED per kept sample.
        lengths: {sequence: length} of the reference.

    Returns:
        {sequence: array of the summed copies, one value per base}.
    """
    total = {seq: np.zeros(n, dtype=np.int32) for seq, n in lengths.items()}
    for path in states_files:
        for seq, start, end, _depth, k in read_state_intervals(path):
            if k:
                total[seq][start:end] += k
    return total


def write_base_counts(total: dict[str, np.ndarray], output_file: str, chunk: int = 1_000_000) -> str:
    """Write the summed copies in the format of ``bedtools genomecov -d``: sequence, position (1-based), value.

    Args:
        total: output of ``sum_copies``.
        output_file: output text file (``Paths.base_depth``).
        chunk: positions written per block.

    Returns:
        ``output_file``.
    """
    os.makedirs(os.path.dirname(output_file), exist_ok=True)
    with open(output_file, "w", encoding="utf-8") as fh:
        for seq, values in total.items():
            for lo in range(0, len(values), chunk):
                block = values[lo : lo + chunk]
                pos = np.arange(lo + 1, lo + 1 + len(block))
                fh.write(
                    "".join(f"{seq}\t{p}\t{v}\n" for p, v in zip(pos.tolist(), block.tolist(), strict=True))
                )
    log.info("Summed copies per base written to %s", output_file)
    return output_file


# --- step reads_candidates -------------------------------------------------------------------------------


def gene_states(states_file: str, genes: list[dict], ploidy: int) -> dict[str, dict]:
    """Per gene: mean depth and the fraction of its bases with each copy number, for one sample.

    Args:
        states_file: the sample's states BED.
        genes: genes with seq_ID, start, end (1-based, inclusive) and id.
        ploidy: 1 or 2.

    Returns:
        {gene id: {"mean_depth", "frac_<k>" for k = 0..ploidy}}.
    """
    by_seq: dict[str, list[dict]] = {}
    for g in genes:
        by_seq.setdefault(g["seq_ID"], []).append(g)
    acc = {g["id"]: {"bases": 0, "depth_sum": 0, "k": [0] * (ploidy + 1)} for g in genes}
    for seq, start, end, depth, k in read_state_intervals(states_file):
        for g in by_seq.get(seq, ()):
            lo, hi = max(start, g["start"] - 1), min(end, g["end"])
            if lo < hi:
                a = acc[g["id"]]
                a["bases"] += hi - lo
                a["depth_sum"] += depth * (hi - lo)
                a["k"][k] += hi - lo
    out = {}
    for gid, a in acc.items():
        n = a["bases"] or 1
        row = {"mean_depth": a["depth_sum"] / n}
        for k in range(ploidy + 1):
            row[f"frac_{k}"] = a["k"][k] / n
        out[gid] = row
    return out


GENOTYPE_NAMES = {1: {0: "D", 1: "R"}, 2: {0: "DD", 1: "RD", 2: "RR"}}


def call_genotype(fractions: list[float], ploidy: int, min_fraction: float) -> str:
    """Genotype of a sample at a gene: the copy number that covers at least ``min_fraction`` of the gene.

    R stands for a copy like the reference, D for a divergent (not aligned) copy; "mixed" when no copy number
    reaches ``min_fraction`` (part of the gene present, or depth between copy numbers).

    Args:
        fractions: fraction of the gene's bases with 0, 1, ... ploidy copies.
        ploidy: 1 or 2.
        min_fraction: ``reads.call_min_fraction``.
    """
    best = max(range(ploidy + 1), key=lambda k: fractions[k])
    if fractions[best] >= min_fraction:
        return GENOTYPE_NAMES[ploidy][best]
    return "mixed"


def overlapping_refseq(gene: dict, refseq_sorted: dict) -> list[str]:
    """IDs of the RefSeq genes that overlap a gene.

    Args:
        gene: seq_ID, start, end.
        refseq_sorted: {seq_ID: [RefSeq feature, ...]} (``gff.load_annotation_refseq``).
    """
    hits = []
    for f in refseq_sorted.get(gene["seq_ID"], ()):
        if f["start"] <= gene["end"] and f["end"] >= gene["start"] and f["id"] not in hits:
            hits.append(f["id"])
    return hits


def write_tsv(rows: list[dict], columns: list[str], path: str) -> str:
    """Write rows as a TSV with a header.

    Args:
        rows: one dict per row.
        columns: column order.
        path: output file (its folder is created).

    Returns:
        ``path``.
    """
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, columns, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: _fmt(row.get(k, "")) for k in columns})
    return path
