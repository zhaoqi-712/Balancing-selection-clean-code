"""The pipeline: ordered steps, each with its outputs, and resume from finished steps.

A finished step writes ``<main>/.balsel/<step>.json`` with a hash of the settings it depends on. On the
next run a step is skipped when that file exists, the hash still matches and its outputs exist. Once a
step runs, every later step runs too.
"""

from __future__ import annotations

import copy
import hashlib
import json
import os
import pickle
import random
import shutil
import subprocess
import time
from collections.abc import Callable
from dataclasses import dataclass, field

import pandas as pd

from . import (
    __version__,
    augustus,
    clinker,
    depth,
    download,
    gff,
    insertions,
    interpro,
    merge,
    positions,
    sequences,
    tables,
)
from .log import get_logger
from .paths import Paths

log = get_logger("pipeline")


class Context:
    """Settings, paths and lazily loaded shared data (annotations, candidates, summary) of one run."""

    def __init__(self, cfg: dict):
        """Set up the run: paths and the assembly list.

        Args:
            cfg: the run settings (``config.load_config``).
        """
        self.cfg = cfg
        self.paths = Paths.from_config(cfg)
        self.assemblies = download.read_assembly_list(cfg["assembly_list"])
        self.genome_num = len(self.assemblies)
        self._cache: dict = {}

    def describe_n(self) -> str:
        """N for the log, e.g. "N = 11 assemblies"."""
        return f"N = {self.genome_num} assemblies"

    @property
    def lower_limit(self) -> float:
        """Lower end of the depth window: N x ``depth.lower_fraction``."""
        return self.genome_num * self.cfg["depth"]["lower_fraction"]

    @property
    def upper_limit(self) -> float:
        """Upper end of the depth window: N x ``depth.upper_fraction``."""
        return self.genome_num * self.cfg["depth"]["upper_fraction"]

    def annotation_refseq(self):
        """Filtered RefSeq annotation (sorted, by ID), read once."""
        if "refseq" not in self._cache:
            ann = self.cfg["annotation"]
            self._cache["refseq"] = gff.load_annotation_refseq(
                self.paths.gff_refseq_filtered, ann["id_label_ref"], ann["type_ref"]
            )
        return self._cache["refseq"]

    def annotation_augustus(self):
        """Filtered AUGUSTUS annotation of the reference (sorted, by ID), read once."""
        if "augustus" not in self._cache:
            ann = self.cfg["annotation"]
            self._cache["augustus"] = gff.load_annotation_augustus(
                self.paths.gff_augustus_filtered, ann["type_augustus"]
            )
        return self._cache["augustus"]

    def candidates(self):
        """(candidate genes, merged candidate regions) from the region depth table, computed once."""
        if "candidates" not in self._cache:
            c = self.cfg["candidates"]
            _, augustus_by_id = self.annotation_augustus()
            self._cache["candidates"] = merge.candidate_regions(
                self.paths.region_depth,
                self.lower_limit,
                self.upper_limit,
                augustus_by_id,
                c["min_gene_length"],
                c["min_overlap"],
                c["merge_rank_distance"],
            )
        return self._cache["candidates"]

    def insertion_view(self) -> Context:
        """The same run with the insertion analysis paths (``Paths.insertion``); shares the annotations."""
        if "insertion_view" not in self._cache:
            view = copy.copy(self)
            view.paths = self.paths.insertion()
            view._cache = {k: v for k, v in self._cache.items() if k in ("refseq", "augustus")}
            self._cache["insertion_view"] = view
        return self._cache["insertion_view"]

    def set_summary(self, summary: list[dict]) -> None:
        """Keep the kept-region summary that a step has just written, for the later steps.

        Args:
            summary: the summary as read back from its JSON file.
        """
        self._cache["summary"] = summary

    def summary(self):
        """The kept-region summary, read from its JSON file once."""
        if "summary" not in self._cache:
            self._cache["summary"] = positions.load_json(self.paths.summary_json)
        return self._cache["summary"]


@dataclass
class Step:
    """One pipeline step.

    ``func`` does the work; ``outputs`` lists the files that must exist for the step to count as done;
    ``config_keys`` are the settings (dotted names) its fingerprint depends on; ``clean`` lists what is
    deleted before it reruns; ``enabled`` says whether it runs with the given settings.
    """

    name: str
    description: str
    func: Callable[[Context], None]
    outputs: Callable[[Paths], list[str]]
    config_keys: list[str] = field(default_factory=list)
    clean: Callable[[Paths], list[str]] = lambda p: []
    enabled: Callable[[dict], bool] = lambda cfg: True


# --- step functions -------------------------------------------------------------------------------------


def step_download(ctx: Context) -> None:
    """Step download: download (or copy) the assemblies and the reference.

    Args:
        ctx: settings, paths and shared data of the run.
    """
    p, cfg = ctx.paths, ctx.cfg
    if cfg["assembly_source"] == "local":
        download.copy_local_assemblies(cfg["assembly_folder"], p.assembly_dir)
    else:
        failed = download.download_genomes(cfg["assembly_list"], p.assembly_dir)
        if failed:
            raise RuntimeError(f"download failed for: {', '.join(failed)}")
    if cfg["reference_source"] == "local":
        download.copy_reference(
            cfg["reference_genome"], cfg["reference_fasta"], cfg["reference_gff"], p.ref_dir
        )
    else:
        download.download_reference(cfg["reference_genome"], p.ref_dir)


def step_align(ctx: Context) -> None:
    """Step align: minimap2 alignment of all assemblies to the reference.

    Args:
        ctx: settings, paths and shared data of the run.
    """
    a = ctx.cfg["alignment"]
    download.align_assemblies(
        ctx.cfg["assembly_list"],
        ctx.paths.ref_assembly,
        ctx.paths.assembly_dir,
        ctx.paths.bam,
        preset=a["minimap2_preset"],
        threads=a["minimap2_threads"],
    )


def step_annotate_reference(ctx: Context) -> None:
    """Step annotate_reference: AUGUSTUS on the reference, FASTA index and filtered annotations.

    Args:
        ctx: settings, paths and shared data of the run.
    """
    p, ann = ctx.paths, ctx.cfg["annotation"]
    augustus.annotate_reference(
        p.ref_assembly,
        ctx.cfg["augustus_species"],
        ctx.cfg["augustus"]["parallel_reference_runs"],
        ctx.cfg["augustus"]["extra_args"],
    )
    subprocess.run(["samtools", "faidx", p.ref_assembly], check=True)
    gff.extract_annotations(
        p.gff_refseq, p.gff_refseq_filtered, ann["type_ref"], ann["key_words"], "annotation.type_ref"
    )
    gff.require_attribute(p.gff_refseq_filtered, ann["id_label_ref"], "annotation.id_label_ref")
    gff.extract_annotations(
        p.gff_augustus,
        p.gff_augustus_filtered,
        ann["type_augustus"],
        ann["key_words"],
        "annotation.type_augustus",
    )
    gff.count_gff_features(p.gff_augustus)


def step_depth(ctx: Context) -> None:
    """Step depth: depth per base and mean depth per gene.

    Args:
        ctx: settings, paths and shared data of the run.
    """
    p, d = ctx.paths, ctx.cfg["depth"]
    log.info(
        "Assemblies N = %d; intermediate depth window %.2f-%.2f",
        ctx.genome_num,
        ctx.lower_limit,
        ctx.upper_limit,
    )
    depth.calculate_depth_all(
        p.gene_depth,
        p.region_depth,
        p.bam,
        p.base_depth,
        p.gff_augustus_filtered,
        lower=ctx.lower_limit,
        upper=ctx.upper_limit,
        distance=int(d["merge_distance"]),
        min_length=int(d["min_region_length"]),
    )


def step_regions(ctx: Context) -> None:
    """Step regions: candidate regions, flanks and allele groups; writes the summary and the dropped regions.

    Args:
        ctx: settings, paths and shared data of the run.
    """
    p = ctx.paths
    ann = ctx.cfg["annotation"]
    gff.create_id_table(p.gff_refseq, p.id_dict, ann["id_label_ref"], "CDS", ann["protein_id_label"])
    augustus_sorted, _ = ctx.annotation_augustus()
    _, merged = ctx.candidates()
    gene_depth = merge.read_depth_table(p.gene_depth)
    dropped: list[dict] = []
    summary = positions.analyze_candidates(
        merged,
        augustus_sorted,
        gene_depth,
        p.bam,
        ctx.assemblies,
        ctx.cfg,
        genome_num=ctx.genome_num,
        dropped_log=dropped,
    )
    positions.save_json(summary, p.summary_json)
    os.makedirs(p.results, exist_ok=True)
    tables.write_dropped_regions(dropped, p.dropped_regions_tsv)
    ctx.set_summary(positions.load_json(p.summary_json))  # the same objects that later steps read


def step_tables(ctx: Context) -> None:
    """Step tables: result tables and statistics files.

    Args:
        ctx: settings, paths and shared data of the run.
    """
    p = ctx.paths
    summary = ctx.summary()
    refseq_sorted, _ = ctx.annotation_refseq()
    augustus_sorted, _ = ctx.annotation_augustus()
    tables.region_genes(summary, refseq_sorted, augustus_sorted, p.region_genes_csv, p.refseq_candidates_txt)
    candidate_data, _ = ctx.candidates()
    cds_dict = gff.csv_to_dict(p.id_dict, "gene_id", "protein_id")
    rows = tables.final_candidates(
        summary, candidate_data, ctx.genome_num, refseq_sorted, cds_dict, tables.chromosome_lengths(p.ref_fai)
    )
    tables.save_final_candidates(rows, p.final_candidates_xlsx)
    tables.write_statistics(p, ctx.genome_num)


def _random_state_file(p: Paths) -> str:
    """File that keeps the state of the random generator between steps "sequences" and "interpro_sequences".

    Args:
        p: the paths of the run.
    """
    return os.path.join(p.state_dir, "random_state.pickle")


def step_sequences(ctx: Context) -> None:
    """Step sequences: sequences and AUGUSTUS for the clinker plots; saves the random state.

    Args:
        ctx: settings, paths and shared data of the run.
    """
    p, e = ctx.paths, ctx.cfg["extraction"]
    # All random draws happen here and in interpro_sequences, in that order (as in the thesis code).
    random.seed(ctx.cfg["seed"])
    sequences.extract_visualization_sequences(
        ctx.summary(),
        reference=ctx.cfg["reference_genome"],
        gff_refseq=p.gff_refseq,
        gff3_augustus=p.gff3_augustus,
        output_path=p.seq_visualization,
        extend=e["extend"],
        ref_assembly=p.ref_assembly,
        assembly_dir=p.assembly_dir,
        number=e["assemblies_visualization"],
        augustus_species=ctx.cfg["augustus_species"],
        augustus_args=ctx.cfg["augustus"]["extra_args"],
        type_ref=ctx.cfg["annotation"]["type_ref"],
        id_label_ref=ctx.cfg["annotation"]["id_label_ref"],
        augustus_workers=int(ctx.cfg["augustus"]["workers"]),
    )
    os.makedirs(p.state_dir, exist_ok=True)
    with open(_random_state_file(p), "wb") as fh:
        pickle.dump(random.getstate(), fh)


def step_clinker_plots(ctx: Context) -> None:
    """Step clinker_plots: clinker HTML plots.

    Args:
        ctx: settings, paths and shared data of the run.
    """
    clinker.run_clinker(
        ctx.paths.seq_visualization,
        ctx.paths.clinker_results,
        ctx.cfg["clinker"]["identity_visualization"],
        "plot",
    )


def step_interpro_sequences(ctx: Context) -> None:
    """Step interpro_sequences: more sequences for InterPro, continuing the random draws.

    Args:
        ctx: settings, paths and shared data of the run.
    """
    p, e = ctx.paths, ctx.cfg["extraction"]
    with open(_random_state_file(p), "rb") as fh:
        random.setstate(pickle.load(fh))  # continue the random stream of step "sequences"
    extra = e["assemblies_interpro"] - e["assemblies_visualization"]
    sequences.extract_interpro_sequences(
        p.seq_interpro,
        ctx.summary(),
        visualization_path=p.seq_visualization,
        extend=e["extend"],
        assembly_dir=p.assembly_dir,
        number=extra,
        augustus_species=ctx.cfg["augustus_species"],
        augustus_args=ctx.cfg["augustus"]["extra_args"],
        augustus_workers=int(ctx.cfg["augustus"]["workers"]),
    )


def step_clinker_data(ctx: Context) -> None:
    """Step clinker_data: clinker comparison tables.

    Args:
        ctx: settings, paths and shared data of the run.
    """
    clinker.run_clinker(
        ctx.paths.seq_interpro, ctx.paths.clinker_data, ctx.cfg["clinker"]["identity_data"], "data"
    )


def step_interpro(ctx: Context) -> None:
    """Step interpro: idiomorph proteins, InterProScan and the annotation table.

    Args:
        ctx: settings, paths and shared data of the run.
    """
    p, ip = ctx.paths, ctx.cfg["interpro"]
    interpro.transform_clinker_tables(p.clinker_data, p.clinker_transformed)
    candidate_dict, _ = interpro.all_region_proteins(p.clinker_transformed, p.seq_interpro, p.protein_dir, ip)
    interpro.run_interproscan_all(
        p.protein_dir, p.interpro_annotation_dir, ip["applications"], int(ip["workers"]), ip["extra_args"]
    )
    interpro.annotation_table(
        candidate_dict,
        p.interpro_annotation_dir,
        interpro.refseq_genes_by_region(p.final_candidates_xlsx),
        p.interpro_xlsx,
    )


def _interpro_on(cfg: dict) -> bool:
    """Whether the InterPro steps run (``interpro.enabled``).

    Args:
        cfg: the run settings.
    """
    return bool(cfg["interpro"]["enabled"])


# --- insertion analysis (insertions.enabled): outputs under <main>/insertions/ ------------------------------


def step_insertion_sites(ctx: Context) -> None:
    """Step insertion_sites: insertion breakpoints and sites.

    Args:
        ctx: settings, paths and shared data of the run.
    """
    p, ins = ctx.paths, ctx.cfg["insertions"]
    insertions.scan(
        p.bam,
        p.insertion_breakpoints,
        p.insertion_sites,
        int(ins["min_length"]),
        int(ins["breakpoint_window"]),
    )


def step_insertion_regions(ctx: Context) -> None:
    """Step insertion_regions: insertion sites in the depth window, flanks and allele groups.

    Args:
        ctx: settings, paths and shared data of the run.
    """
    view = ctx.insertion_view()
    p = view.paths
    ann = ctx.cfg["annotation"]
    gff.create_id_table(p.gff_refseq, p.id_dict, ann["id_label_ref"], "CDS", ann["protein_id_label"])
    augustus_sorted, _ = ctx.annotation_augustus()
    sites = insertions.candidate_sites(
        insertions.read_sites(p.insertion_sites), ctx.lower_limit, ctx.upper_limit
    )
    log.info(
        "Insertion sites with %.2f-%.2f reference assemblies: %d",
        ctx.lower_limit,
        ctx.upper_limit,
        len(sites),
    )
    gene_depth = merge.read_depth_table(p.gene_depth)
    dropped: list[dict] = []
    refseq_sorted, _ = ctx.annotation_refseq()
    summary = insertions.analyze_sites(
        sites,
        augustus_sorted,
        gene_depth,
        p.bam,
        ctx.assemblies,
        ctx.cfg,
        genome_num=ctx.genome_num,
        dropped_log=dropped,
        annotation_refseq=refseq_sorted,
    )
    positions.save_json(summary, p.summary_json)
    os.makedirs(p.results, exist_ok=True)
    tables.write_dropped_regions(dropped, p.dropped_regions_tsv)
    view.set_summary(positions.load_json(p.summary_json))


def step_insertion_tables(ctx: Context) -> None:
    """Step insertion_tables: result tables of the insertion regions.

    Args:
        ctx: settings, paths and shared data of the run.
    """
    view = ctx.insertion_view()
    p = view.paths
    summary = view.summary()
    refseq_sorted, _ = ctx.annotation_refseq()
    augustus_sorted, _ = ctx.annotation_augustus()
    tables.region_genes(summary, refseq_sorted, augustus_sorted, p.region_genes_csv, p.refseq_candidates_txt)
    cds_dict = gff.csv_to_dict(p.id_dict, "gene_id", "protein_id")
    carriers = {s.name: s.insertion for s in insertions.read_sites(p.insertion_sites)}
    rows = tables.final_insertions(
        summary, ctx.genome_num, refseq_sorted, cds_dict, tables.chromosome_lengths(p.ref_fai), carriers
    )
    tables.save_final_candidates(rows, p.final_candidates_xlsx)
    tables.insertion_statistics(p, p.insertion_sites)


def step_insertion_interpro(ctx: Context) -> None:
    """Step ``interpro`` on the insertion regions.

    Regions between genes are anchored at their two neighbouring genes, so only the inserted genes are
    annotated (the reference group has none). Regions without anchor genes are listed in
    ``results/regions_without_anchor.tsv``.

    Args:
        ctx: settings, paths and shared data of the run.
    """
    view = ctx.insertion_view()
    p, ip = view.paths, ctx.cfg["interpro"]
    settings = {**ip, "max_reference_gene_tries": int(ctx.cfg["insertions"]["max_reference_gene_tries"])}
    interpro.transform_clinker_tables(p.clinker_data, p.clinker_transformed)
    candidate_dict, failures = interpro.all_region_proteins(
        p.clinker_transformed,
        p.seq_interpro,
        p.protein_dir,
        settings,
        anchor_at_region_genes=set(insertions.regions_between_genes(view.summary())),
    )
    pd.DataFrame(failures, columns=["genomic_region", "failed_side", "genes_tried_per_side"]).to_csv(
        os.path.join(p.results, "regions_without_anchor.tsv"), sep="\t", index=False
    )
    interpro.run_interproscan_all(
        p.protein_dir, p.interpro_annotation_dir, ip["applications"], int(ip["workers"]), ip["extra_args"]
    )
    interpro.annotation_table(
        candidate_dict,
        p.interpro_annotation_dir,
        interpro.refseq_genes_by_region(p.final_candidates_xlsx),
        p.interpro_xlsx,
    )


def _insertions_on(cfg: dict) -> bool:
    """Whether the insertion steps run (``insertions.enabled``).

    Args:
        cfg: the run settings.
    """
    return bool(cfg["insertions"]["enabled"])


def _insertion_step(step: Step) -> Step:
    """A characterisation step of the depth analysis, run again on the insertion regions.

    The new step is named ``insertion_<name>``, reads and writes the insertion paths (``Paths.insertion``)
    and runs only with ``insertions.enabled``; for "interpro" it uses ``step_insertion_interpro``.

    Args:
        step: the depth-analysis step.
    """
    func = (
        step_insertion_interpro
        if step.name == "interpro"
        else (lambda ctx, f=step.func: f(ctx.insertion_view()))
    )
    keys = step.config_keys + (["insertions.max_reference_gene_tries"] if step.name == "interpro" else [])
    return Step(
        f"insertion_{step.name}",
        f"{step.description} (insertion regions)",
        func,
        lambda p, o=step.outputs: o(p.insertion()),
        keys,
        clean=lambda p, c=step.clean: c(p.insertion()),
        enabled=lambda cfg, e=step.enabled: _insertions_on(cfg) and e(cfg),
    )


STEPS: list[Step] = [
    Step(
        "download",
        "download assemblies and reference from NCBI, or copy local files",
        step_download,
        lambda p: [p.ref_assembly, p.gff_refseq, p.assembly_dir],
        [
            "species",
            "reference_genome",
            "assembly_list",
            "reference_fasta",
            "reference_gff",
            "reference_source",
            "assembly_source",
            "assembly_folder",
        ],
    ),
    Step(
        "align",
        "minimap2 alignment of all assemblies to the reference",
        step_align,
        lambda p: [p.bam, f"{p.bam}.bai"],
        ["alignment.minimap2_preset"],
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
        "depth",
        "depth per base and mean depth per gene",
        step_depth,
        lambda p: [p.gene_depth, p.region_depth, p.base_depth],
        ["depth"],
        clean=lambda p: [p.depth_dir],
    ),
    Step(
        "regions",
        "candidate regions, flanks and allele groups",
        step_regions,
        lambda p: [p.summary_json, p.id_dict, p.dropped_regions_tsv],
        ["candidates", "flanks"],
    ),
    # "tables" has no settings of its own; it reruns whenever "regions" (or an earlier step) does
    Step(
        "tables",
        "result tables and statistics",
        step_tables,
        lambda p: [p.region_genes_csv, p.final_candidates_xlsx, p.refseq_candidates_txt, p.statistics],
        clean=lambda p: [p.statistics],
    ),
    Step(
        "sequences",
        "sequences and AUGUSTUS for the clinker plots",
        step_sequences,
        lambda p: [p.seq_visualization, _random_state_file(p)],
        ["seed", "extraction", "augustus.extra_args"],
        clean=lambda p: [p.seq_visualization],
    ),
    Step(
        "clinker_plots",
        "clinker HTML plots",
        step_clinker_plots,
        lambda p: [p.clinker_results],
        ["clinker.identity_visualization"],
        clean=lambda p: [p.clinker_results],
    ),
    Step(
        "interpro_sequences",
        "extra sequences for InterPro",
        step_interpro_sequences,
        lambda p: [p.seq_interpro],
        ["seed", "extraction", "augustus.extra_args"],
        clean=lambda p: [p.seq_interpro],
        enabled=_interpro_on,
    ),
    Step(
        "clinker_data",
        "clinker comparison tables",
        step_clinker_data,
        lambda p: [p.clinker_data],
        ["clinker.identity_data"],
        clean=lambda p: [p.clinker_data],
        enabled=_interpro_on,
    ),
    Step(
        "interpro",
        "idiomorph proteins and InterProScan",
        step_interpro,
        lambda p: [p.interpro_xlsx],
        ["interpro"],
        clean=lambda p: [p.clinker_transformed, p.protein_dir],
        enabled=_interpro_on,
    ),
]

_INSERTION_DEPTH_KEYS = ["depth.lower_fraction", "depth.upper_fraction"]

STEPS += [
    Step(
        "insertion_sites",
        "insertions relative to the reference: breakpoints and sites",
        step_insertion_sites,
        lambda p: [p.insertion_breakpoints, p.insertion_sites],
        ["insertions.min_length", "insertions.breakpoint_window"],
        enabled=_insertions_on,
    ),
    Step(
        "insertion_regions",
        "insertion sites in the depth window, flanks and allele groups",
        step_insertion_regions,
        lambda p: [p.insertion().summary_json, p.insertion().dropped_regions_tsv],
        _INSERTION_DEPTH_KEYS + ["flanks", "insertions.min_carrier_fraction"],
        enabled=_insertions_on,
    ),
    Step(
        "insertion_tables",
        "result tables of the insertion regions",
        step_insertion_tables,
        lambda p: [
            p.insertion().region_genes_csv,
            p.insertion().final_candidates_xlsx,
            p.insertion().statistics,
        ],
        clean=lambda p: [p.insertion().statistics],
        enabled=_insertions_on,
    ),
] + [
    _insertion_step(s)
    for s in STEPS
    if s.name in ("sequences", "clinker_plots", "interpro_sequences", "clinker_data", "interpro")
]

STEP_NAMES = [s.name for s in STEPS]


# --- runner ---------------------------------------------------------------------------------------------


def _get(cfg: dict, dotted: str):
    """A setting by its dotted name, e.g. "flanks.upstream_genes".

    Args:
        cfg: the run settings.
        dotted: section and name separated by dots.
    """
    value = cfg
    for part in dotted.split("."):
        value = value[part]
    return value


# Settings added or removed since the first runs, per earlier version (oldest last). A fingerprint written
# by an earlier version is still accepted while the settings added since then keep their defaults, which
# give the same results.
EARLIER_VERSIONS = [
    {  # phase 5 up to 70ce73b
        "added": {
            "annotation.protein_id_label": "protein_id",
            "flanks.group_by": "region",
            "flanks.group_min_coverage": 0.9,
        },
        "removed": {},
    },
    {  # phase 3 and 4 (the reported runs)
        "added": {
            "flanks.min_depth_fraction": 0.2,
            "flanks.depth_rule": "either",
            "flanks.min_group_fraction": 0.1,
            "augustus.extra_args": [],
            "interpro.extra_args": ["--goterms"],
        },
        "removed": {"annotation.id_label_augustus": "gene_id"},
    },
]


# Optional local input files: left out of the fingerprint when not set (so runs made before these
# settings existed stay valid), and fingerprinted by content when set (so the path does not matter).
LOCAL_FILE_KEYS = ("reference_fasta", "reference_gff")


def _md5(path: str) -> str:
    """MD5 of a file's content.

    Args:
        path: the file.
    """
    digest = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def step_fingerprint(step: Step, cfg: dict, version: int = 0) -> str:
    """Hash of the settings a step depends on.

    Local files count by content (md5), not by path, so the same file reached through another path (e.g.
    /scratch vs /gpfs/.../scratch) is not a change.

    Args:
        step: the step.
        cfg: the run settings.
        version: 0 for the current hash; k > 0 for the hash that the earlier version EARLIER_VERSIONS[k - 1]
            would have written (it includes the assembly_list path and has the settings of that time).

    Returns:
        The first 16 hex digits of a SHA-256.
    """
    legacy = version > 0
    data = copy.deepcopy({k: _get(cfg, k) for k in step.config_keys})
    for earlier in EARLIER_VERSIONS[:version]:
        for key, default in earlier["added"].items():
            _pop_setting(data, key, default)
        for key, value in earlier["removed"].items():
            section, name = key.split(".")
            if isinstance(data.get(section), dict):
                data[section][name] = value
    for key in LOCAL_FILE_KEYS:
        if key in data:
            path = data.pop(key)
            if path:
                data[f"{key}_md5"] = _md5(path)
    for key in ("reference_source", "assembly_source"):
        # the default "ncbi" is left out, so runs made before these settings existed keep their fingerprint
        if key in data and data[key] == "ncbi":
            del data[key]
    if "assembly_folder" in data:
        folder = data.pop("assembly_folder")
        if folder:
            data["assembly_folder_files"] = [
                (os.path.basename(f), os.path.getsize(f)) for f in download.local_fasta_files(folder)
            ]
    if isinstance(data.get("interpro"), dict):
        data["interpro"] = {k: v for k, v in data["interpro"].items() if k != "workers"}
    if "assembly_list" in data:
        with open(cfg["assembly_list"], "rb") as fh:
            data["assembly_list_md5"] = hashlib.md5(fh.read()).hexdigest()
        if not legacy:
            del data["assembly_list"]
    text = json.dumps(data, sort_keys=True, default=str)
    return hashlib.sha256(text.encode()).hexdigest()[:16]


def _pop_setting(data: dict, key: str, default) -> None:
    """Remove a setting from the fingerprint data if it has its default value.

    Args:
        data: fingerprint data (changed in place).
        key: the setting, "section.name" or a top-level name.
        default: the value it had before the setting existed.
    """
    if key in data:
        if data[key] == default:
            del data[key]
        return
    section, name = key.split(".")
    if isinstance(data.get(section), dict) and name in data[section] and data[section][name] == default:
        del data[section][name]


def _state_path(p: Paths, step: Step) -> str:
    """State file of a step: ``<main>/.balsel/<step>.json``.

    Args:
        p: the paths of the run.
        step: the step.
    """
    return os.path.join(p.state_dir, f"{step.name}.json")


def step_is_current(step: Step, ctx: Context) -> tuple[bool, str]:
    """Whether a step is done with the current settings and its outputs exist.

    Args:
        step: the step.
        ctx: settings, paths and shared data of the run.

    Returns:
        (True, "done") or (False, the reason).
    """
    path = _state_path(ctx.paths, step)
    if not os.path.exists(path):
        return False, "not run before"
    with open(path) as fh:
        state = json.load(fh)
    # a fingerprint written by an earlier version is still accepted, so existing runs are not redone
    accepted = [step_fingerprint(step, ctx.cfg, version) for version in range(len(EARLIER_VERSIONS) + 1)]
    if state.get("fingerprint") not in accepted:
        return False, "settings changed"
    missing = [o for o in step.outputs(ctx.paths) if not os.path.exists(o)]
    if missing:
        return False, f"output missing: {missing[0]}"
    return True, "done"


def upgrade_state(step: Step, ctx: Context) -> None:
    """Rewrite the state of a done step whose fingerprint came from an earlier version.

    Later runs then no longer depend on what earlier versions hashed (e.g. the assembly_list path).

    Args:
        step: the step.
        ctx: settings, paths and shared data of the run.
    """
    path = _state_path(ctx.paths, step)
    with open(path) as fh:
        state = json.load(fh)
    current = step_fingerprint(step, ctx.cfg)
    if state.get("fingerprint") != current:
        state["earlier_fingerprint"] = state.get("fingerprint")
        state["fingerprint"] = current
        with open(path, "w") as fh:
            json.dump(state, fh, indent=2)
        log.info("[%s] state from an earlier version updated", step.name)


def _safe_remove(path: str, main: str) -> None:
    """Delete a file or folder, but only inside the run folder.

    Args:
        path: what to delete.
        main: the run folder.

    Raises:
        RuntimeError: ``path`` is outside ``main``.
    """
    real, root = os.path.realpath(path), os.path.realpath(main)
    if not real.startswith(root + os.sep):
        raise RuntimeError(f"refusing to delete {path}: outside {main}")
    if os.path.isdir(real):
        shutil.rmtree(real)
    elif os.path.exists(real):
        os.remove(real)


def run_pipeline(
    cfg: dict,
    from_step: str | None = None,
    to_step: str | None = None,
    force: bool = False,
    dry_run: bool = False,
) -> list[tuple[str, str]]:
    """Run the steps in order, skipping those that are done with the same settings.

    Once a step runs, every later step runs too.

    Args:
        cfg: the run settings.
        from_step: rerun from this step (earlier steps must be done); None starts at the first step not done.
        to_step: stop after this step; None runs to the end.
        force: rerun every step.
        dry_run: only report which steps would run.

    Returns:
        [(step name, "ran" | "skipped" | "disabled" | "would run (...)")].
    """
    steps, step_names, context_class = STEPS, STEP_NAMES, Context
    if cfg.get("input_type") == "reads":  # test branch: Illumina reads instead of assemblies
        from . import reads_pipeline

        steps, step_names, context_class = (
            reads_pipeline.READS_STEPS,
            reads_pipeline.READS_STEP_NAMES,
            reads_pipeline.ReadsContext,
        )
    elif cfg["assembly_source"] == "local":
        pairs = download.write_local_assembly_list(
            cfg["assembly_folder"],
            cfg["assembly_list"],
            os.path.join(os.path.dirname(cfg["assembly_list"]), "local_assemblies.tsv"),
        )
        log.info(
            "Local assemblies: %d FASTA files in %s, IDs %s to %s (table: local_assemblies.tsv)",
            len(pairs),
            cfg["assembly_folder"],
            pairs[0][0],
            pairs[-1][0],
        )
    ctx = context_class(cfg)
    p = ctx.paths
    os.makedirs(p.state_dir, exist_ok=True)
    for name in (from_step, to_step):
        if name and name not in step_names:
            raise ValueError(f"unknown step '{name}'; steps: {', '.join(step_names)}")
    start_idx = step_names.index(from_step) if from_step else 0
    end_idx = step_names.index(to_step) if to_step else len(steps) - 1
    log.info(
        "balsel %s; species %s; %s; outputs in %s",
        __version__,
        cfg["species"],
        ctx.describe_n(),
        p.main,
    )

    report = []
    rerun_rest = force
    for idx, step in enumerate(steps):
        if idx > end_idx:
            break
        if not step.enabled(cfg):
            report.append((step.name, "disabled"))
            continue
        current, reason = step_is_current(step, ctx)
        if idx < start_idx:
            if not current:
                raise RuntimeError(
                    f"cannot start at '{from_step}': step '{step.name}' is not done ({reason})"
                )
            if not dry_run:
                upgrade_state(step, ctx)
            report.append((step.name, "skipped"))
            continue
        requested = from_step is not None and idx == start_idx
        if current and not rerun_rest and not requested:
            log.info("[%s] up to date, skipped", step.name)
            if not dry_run:
                upgrade_state(step, ctx)
            report.append((step.name, "skipped"))
            continue
        if dry_run:
            report.append((step.name, f"would run ({reason if not current else 'requested'})"))
            rerun_rest = True
            continue
        log.info("[%s] %s (%s)", step.name, step.description, reason if not current else "rerun requested")
        for path in step.clean(p):
            if os.path.exists(path):
                _safe_remove(path, p.main)
        t0 = time.time()
        step.func(ctx)
        elapsed = time.time() - t0
        with open(_state_path(p, step), "w") as fh:
            json.dump(
                {
                    "step": step.name,
                    "fingerprint": step_fingerprint(step, cfg),
                    "seconds": round(elapsed, 1),
                    "finished": time.strftime("%Y-%m-%dT%H:%M:%S"),
                    "balsel_version": __version__,
                },
                fh,
                indent=2,
            )
        log.info("[%s] finished in %.1f s", step.name, elapsed)
        report.append((step.name, "ran"))
        rerun_rest = True
    return report
