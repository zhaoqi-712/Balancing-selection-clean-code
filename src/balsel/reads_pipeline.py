"""Steps of the reads mode (``input_type: reads``, test branch): from Illumina reads to candidate genes.

Steps: reference -> annotate_reference -> reads_qc -> reads_map -> reads_coverage -> reads_presence -> depth ->
reads_candidates. ``annotate_reference`` and the depth window are those of the assembly mode; see ``reads``
for what is different.
"""

from __future__ import annotations

import os

from . import depth, download, reads
from .log import get_logger
from .pipeline import Context, Step, step_annotate_reference

log = get_logger("reads_pipeline")


class ReadsContext(Context):
    """Run context of the reads mode: the samples instead of an assembly list, and N in copies."""

    def __init__(self, cfg: dict):
        """Set up the run: paths and the sample table.

        Args:
            cfg: the run settings (``config.load_config``) with ``input_type: reads``.
        """
        from .paths import Paths

        self.cfg = cfg
        self.paths = Paths.from_config(cfg)
        self.rpaths = reads.ReadsPaths.from_main(self.paths.main, cfg["species"])
        self.samples = reads.read_samples(cfg["reads"]["samples"])
        self.assemblies = [s.name for s in self.samples]
        self.ploidy = int(cfg["reads"]["ploidy"])
        self._cache: dict = {}

    def kept_samples(self) -> list[str]:
        """Samples that passed the sample QC of step reads_coverage (all samples before it ran)."""
        if os.path.exists(self.rpaths.kept_samples):
            return download.read_assembly_list(self.rpaths.kept_samples)
        return list(self.assemblies)

    @property
    def genome_num(self) -> int:
        """N: kept samples x ploidy, the number of genome copies the depth window refers to."""
        return len(self.kept_samples()) * self.ploidy

    def describe_n(self) -> str:
        """N for the log."""
        return (
            f"{len(self.samples)} samples ({len(self.kept_samples())} kept), ploidy {self.ploidy}, "
            f"N = {self.genome_num} copies"
        )


# --- step functions --------------------------------------------------------------------------------------


def step_reference(ctx: ReadsContext) -> None:
    """Step reference: download or copy the reference genome and its GFF3.

    Args:
        ctx: settings, paths and shared data of the run.
    """
    cfg, p = ctx.cfg, ctx.paths
    if cfg["reference_source"] == "local":
        download.copy_reference(
            cfg["reference_genome"], cfg["reference_fasta"], cfg["reference_gff"], p.ref_dir
        )
    else:
        download.download_reference(cfg["reference_genome"], p.ref_dir)


def step_reads_qc(ctx: ReadsContext) -> None:
    """Step reads_qc: trim every sample with fastp (or nothing when ``reads.fastp`` is false).

    Args:
        ctx: settings, paths and shared data of the run.
    """
    r = ctx.cfg["reads"]
    os.makedirs(ctx.rpaths.qc_dir, exist_ok=True)
    rows = []
    for sample in ctx.samples:
        row = {"sample": sample.name, "paired": bool(sample.r2)}
        if r["fastp"]:
            row.update(reads.run_fastp(sample, ctx.rpaths, int(r["threads"]), r["fastp_args"]))
            log.info("[%s] fastp: %d -> %d reads", sample.name, row["reads_before"], row["reads_after"])
        rows.append(row)
    reads.write_sample_qc(rows, f"{ctx.rpaths.qc_dir}/fastp_summary.tsv")


def step_reads_map(ctx: ReadsContext) -> None:
    """Step reads_map: map every sample on its own to the reference (one BAM per sample).

    Args:
        ctx: settings, paths and shared data of the run.
    """
    r = ctx.cfg["reads"]
    reads.index_reference(ctx.paths.ref_assembly, ctx.rpaths, r["aligner"])
    for sample in ctx.samples:
        files = reads.qc_inputs(sample, ctx.rpaths, r["fastp"])
        reads.map_sample(
            sample.name,
            files,
            ctx.paths.ref_assembly,
            ctx.rpaths,
            r["aligner"],
            int(r["threads"]),
            r["mark_duplicates"],
        )
        log.info("[%s] mapped: %s", sample.name, ctx.rpaths.bam(sample.name))


def step_reads_coverage(ctx: ReadsContext) -> None:
    """Step reads_coverage: depth per base, median depth, copy state per base and the sample QC.

    Writes ``reads/sample_qc.tsv`` (one row per sample, with the reason a sample is left out) and
    ``reads/kept_samples.txt`` (the samples that make up N).

    Args:
        ctx: settings, paths and shared data of the run.
    """
    r, rp = ctx.cfg["reads"], ctx.rpaths
    ploidy = ctx.ploidy
    rows = []
    for sample in ctx.samples:
        bam = rp.bam(sample.name)
        per_base = reads.run_mosdepth(
            bam, f"{rp.coverage_dir}/{sample.name}", int(r["min_mapq"]), int(r["threads"])
        )
        median = reads.median_depth(per_base)
        stats = reads.write_states(
            per_base, rp.states(sample.name), median, ploidy, float(r["max_copy_deviation"])
        )
        os.remove(per_base)  # the states file holds the same intervals plus the copy state
        total = sum(v for k, v in stats.items() if k != "ambiguous") or 1
        row = {"sample": sample.name, **reads.mapping_stats(bam), "median_depth": median}
        for k in range(ploidy + 1):
            row[f"fraction_{k}_copies"] = stats[k] / total
        row["fraction_ambiguous"] = stats["ambiguous"] / total
        row["left_out"] = reads.keep_sample(
            row, float(r["min_median_depth"]), float(r["min_mapped_fraction"])
        )
        rows.append(row)
        log.info(
            "[%s] median depth %.1f, mapped %.3f, ambiguous bases %.4f%s",
            sample.name,
            median,
            row["mapped_fraction"],
            row["fraction_ambiguous"],
            f" -> left out: {row['left_out']}" if row["left_out"] else "",
        )
    reads.write_sample_qc(rows, rp.sample_qc)
    kept = [row["sample"] for row in rows if not row["left_out"]]
    if not kept:
        raise RuntimeError(f"no sample passed the sample QC; see {rp.sample_qc}")
    with open(rp.kept_samples, "w", encoding="utf-8") as fh:
        fh.write("".join(f"{s}\n" for s in kept))
    log.info("%d of %d samples kept; N = %d copies", len(kept), len(rows), len(kept) * ploidy)


def step_reads_presence(ctx: ReadsContext) -> None:
    """Step reads_presence: sum of the copy states of the kept samples per base (the "depth" of this mode).

    Args:
        ctx: settings, paths and shared data of the run.
    """
    lengths = reads.read_fai(ctx.paths.ref_fai)
    files = [ctx.rpaths.states(s) for s in ctx.kept_samples()]
    total = reads.sum_copies(files, lengths)
    reads.write_base_counts(total, ctx.paths.base_depth)


def step_reads_depth(ctx: ReadsContext) -> None:
    """Step depth: mean summed copies per gene and the intermediate window, as in the assembly mode.

    Args:
        ctx: settings, paths and shared data of the run.
    """
    p, d = ctx.paths, ctx.cfg["depth"]
    log.info("N = %d copies; intermediate window %.2f-%.2f", ctx.genome_num, ctx.lower_limit, ctx.upper_limit)
    depth.average_depth(p.base_depth, p.gff_augustus_filtered, p.gene_depth)
    positions = depth.intermediate_depth_positions(
        p.base_depth, ctx.lower_limit, ctx.upper_limit, int(d["merge_distance"]), int(d["min_region_length"])
    )
    depth.average_depth(positions, p.gff_augustus_filtered, p.region_depth)


def step_reads_candidates(ctx: ReadsContext) -> None:
    """Step reads_candidates: candidate genes and regions, and the genotype of every sample at every candidate gene.

    Writes, in ``results/``: ``<species>_reads_candidate_genes.tsv``, ``<species>_reads_candidate_regions.tsv``,
    ``<species>_reads_sample_calls.tsv`` (one row per gene and sample) and ``<species>_reads_call_counts.tsv``
    (per gene: number of samples with each genotype).

    Args:
        ctx: settings, paths and shared data of the run.
    """
    r, rp, ploidy = ctx.cfg["reads"], ctx.rpaths, ctx.ploidy
    genes, regions = ctx.candidates()
    refseq_sorted, _ = ctx.annotation_refseq()
    region_of = {
        g: reg["region_name"] for regs in regions.values() for reg in regs for g in reg["gene_included"]
    }
    gene_rows = []
    for g in genes:
        gene_rows.append(
            {
                "gene": g["id"],
                "region": region_of.get(g["id"], ""),
                "seq_ID": g["seq_ID"],
                "start": g["start"],
                "end": g["end"],
                "mean_copies_in_window": float(g["depth"]),
                "N_copies": ctx.genome_num,
                "RefSeq_genes": ",".join(reads.overlapping_refseq(g, refseq_sorted)),
            }
        )
    reads.write_tsv(
        gene_rows,
        ["gene", "region", "seq_ID", "start", "end", "mean_copies_in_window", "N_copies", "RefSeq_genes"],
        rp.candidate_genes,
    )
    region_rows = []
    for regs in regions.values():
        for reg in regs:
            region_rows.append(
                {
                    "region": reg["region_name"],
                    "seq_ID": reg["seq_ID"],
                    "start": reg["start"],
                    "end": reg["end"],
                    "genes": ",".join(reg["gene_included"]),
                    "gene_number": reg["gene_number"],
                }
            )
    reads.write_tsv(
        region_rows, ["region", "seq_ID", "start", "end", "genes", "gene_number"], rp.candidate_regions
    )

    names = list(reads.GENOTYPE_NAMES[ploidy].values()) + ["mixed"]
    calls, counts = [], {g["id"]: dict.fromkeys(names, 0) for g in genes}
    for sample in ctx.kept_samples():
        states = reads.gene_states(rp.states(sample), genes, ploidy)
        for g in genes:
            s = states[g["id"]]
            fractions = [s[f"frac_{k}"] for k in range(ploidy + 1)]
            call = reads.call_genotype(fractions, ploidy, float(r["call_min_fraction"]))
            counts[g["id"]][call] += 1
            calls.append(
                {"gene": g["id"], "region": region_of.get(g["id"], ""), "sample": sample, **s, "call": call}
            )
    frac_cols = [f"frac_{k}" for k in range(ploidy + 1)]
    reads.write_tsv(calls, ["gene", "region", "sample", "mean_depth", *frac_cols, "call"], rp.sample_calls)
    count_rows = [{"gene": g["id"], "region": region_of.get(g["id"], ""), **counts[g["id"]]} for g in genes]
    reads.write_tsv(count_rows, ["gene", "region", *names], rp.sample_call_counts)
    log.info(
        "%d candidate genes in %d regions; tables in %s",
        len(genes),
        len(region_rows),
        os.path.dirname(rp.candidate_genes),
    )


def _rp(p) -> reads.ReadsPaths:
    """Reads-mode paths for a ``Paths`` (the species is the last folder of ``main``).

    Args:
        p: the run's ``Paths``.
    """
    return reads.ReadsPaths.from_main(p.main, os.path.basename(p.main))


READS_KEYS = ["reads.samples", "reads.ploidy"]

READS_STEPS: list[Step] = [
    Step(
        "reference",
        "download or copy the reference genome",
        step_reference,
        lambda p: [p.ref_assembly, p.gff_refseq],
        ["species", "reference_genome", "reference_fasta", "reference_gff", "reference_source"],
    ),
    Step(
        "annotate_reference",
        "AUGUSTUS on the reference, filtered annotations",
        step_annotate_reference,
        lambda p: [
            p.gff_augustus,
            p.gff3_augustus,
            p.ref_fai,
            p.gff_refseq_filtered,
            p.gff_augustus_filtered,
        ],
        ["augustus_species", "annotation", "augustus.extra_args"],
    ),
    Step(
        "reads_qc",
        "fastp trimming of every sample",
        step_reads_qc,
        lambda p: [f"{_rp(p).qc_dir}/fastp_summary.tsv"],
        ["reads.samples", "reads.fastp", "reads.fastp_args"],
        clean=lambda p: [_rp(p).qc_dir],
    ),
    Step(
        "reads_map",
        "map every sample to the reference (one BAM per sample)",
        step_reads_map,
        lambda p: [_rp(p).bam_dir],
        ["reads.aligner", "reads.mark_duplicates"],
        clean=lambda p: [_rp(p).bam_dir, os.path.dirname(_rp(p).bwa_index)],
    ),
    Step(
        "reads_coverage",
        "depth per base, copy states and sample QC",
        step_reads_coverage,
        lambda p: [_rp(p).sample_qc, _rp(p).kept_samples],
        [
            *READS_KEYS,
            "reads.min_mapq",
            "reads.max_copy_deviation",
            "reads.min_median_depth",
            "reads.min_mapped_fraction",
        ],
        clean=lambda p: [_rp(p).coverage_dir],
    ),
    Step(
        "reads_presence",
        "sum of the copy states of all samples per base",
        step_reads_presence,
        lambda p: [p.base_depth],
        [],
    ),
    Step(
        "depth",
        "mean summed copies per gene, intermediate window",
        step_reads_depth,
        lambda p: [p.gene_depth, p.region_depth],
        ["depth"],
    ),
    Step(
        "reads_candidates",
        "candidate genes, regions and per-sample genotypes",
        step_reads_candidates,
        lambda p: [_rp(p).candidate_genes, _rp(p).candidate_regions, _rp(p).sample_calls],
        ["candidates", "reads.call_min_fraction"],
    ),
]

READS_STEP_NAMES = [s.name for s in READS_STEPS]
