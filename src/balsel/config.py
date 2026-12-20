"""Load and check the YAML run configuration."""

from __future__ import annotations

import copy
import hashlib
import json
import os
from importlib import resources

import yaml

REQUIRED = ("species", "augustus_species", "base_path")
SOURCES = ("ncbi", "local")
LOCAL_REFERENCE_NAME = "local_reference"
LOCAL_ASSEMBLY_LIST = "local_assemblies.txt"


class ConfigError(ValueError):
    """Raised for a missing or invalid setting."""


def _deep_update(base: dict, new: dict, prefix: str = "") -> dict:
    """Copy the settings of ``new`` into ``base``, section by section; unknown settings are an error.

    Args:
        base: settings to update (changed in place), e.g. the defaults.
        new: settings to apply, e.g. the user's YAML file.
        prefix: name of the enclosing section with a trailing dot, for error messages ("" at the top).

    Returns:
        ``base``.
    """
    for key, value in new.items():
        if key not in base:
            raise ConfigError(f"unknown setting '{prefix}{key}'")
        if isinstance(base[key], dict):
            if not isinstance(value, dict):
                raise ConfigError(f"setting '{prefix}{key}' must be a mapping")
            _deep_update(base[key], value, f"{prefix}{key}.")
        else:
            base[key] = value
    return base


def default_config() -> dict:
    """Read the default settings (``default_config.yml`` in the package).

    Returns:
        The settings as nested dicts.
    """
    text = resources.files("balsel").joinpath("default_config.yml").read_text(encoding="utf-8")
    return yaml.safe_load(text)


def load_config(path: str | None = None, overrides: dict | None = None) -> dict:
    """Load the run settings: the defaults, updated with the YAML file and ``overrides``, checked and completed.

    Relative paths become absolute, an empty ``extra_args`` becomes [], and the assembly list path is filled
    in when it is not set.

    Args:
        path: YAML file with the user's settings; None uses the defaults only.
        overrides: extra settings applied after the file (same nesting as the YAML), e.g. from tests.

    Returns:
        The complete settings.

    Raises:
        ConfigError: a setting is missing, unknown or invalid, or a given file or folder does not exist.
    """
    cfg = default_config()
    if path:
        with open(path, encoding="utf-8") as fh:
            user = yaml.safe_load(fh) or {}
        _deep_update(cfg, user)
    if overrides:
        _deep_update(cfg, overrides)
    validate(cfg)
    for section in ("augustus", "interpro"):
        if cfg[section]["extra_args"] is None:  # "extra_args:" with no value means no extra options
            cfg[section]["extra_args"] = []
    # relative paths are relative to the working directory
    cfg["base_path"] = os.path.abspath(cfg["base_path"])
    if cfg["reference_source"] == "local" and not cfg["reference_genome"]:
        cfg["reference_genome"] = LOCAL_REFERENCE_NAME
    if cfg["input_type"] == "reads":
        cfg["reads"]["samples"] = os.path.abspath(cfg["reads"]["samples"])
        if not os.path.isfile(cfg["reads"]["samples"]):
            raise ConfigError(f"reads.samples: file not found: {cfg['reads']['samples']}")
        if cfg["reads"]["fastp_args"] is None:
            cfg["reads"]["fastp_args"] = []
    elif cfg["assembly_source"] == "local":
        cfg["assembly_folder"] = os.path.abspath(cfg["assembly_folder"])
        if not os.path.isdir(cfg["assembly_folder"]):
            raise ConfigError(f"assembly_folder: folder not found: {cfg['assembly_folder']}")
        # the list of IDs (LOC_000001.1, ...) is written there when a run starts
        cfg["assembly_list"] = os.path.join(
            cfg["base_path"], cfg["species"], "genome_accessions", LOCAL_ASSEMBLY_LIST
        )
    elif not cfg["assembly_list"]:
        cfg["assembly_list"] = os.path.join(cfg["base_path"], "genome_accessions", f"{cfg['species']}.txt")
    if cfg["assembly_list"]:
        cfg["assembly_list"] = os.path.abspath(cfg["assembly_list"])
    for key in ("reference_fasta", "reference_gff"):
        if cfg[key]:
            cfg[key] = os.path.abspath(cfg[key])
            if not os.path.isfile(cfg[key]):
                raise ConfigError(f"{key}: file not found: {cfg[key]}")
    return cfg


def validate(cfg: dict) -> None:
    """Check the settings; does not change them.

    Args:
        cfg: the merged settings (defaults plus the user's file).

    Raises:
        ConfigError: with a message that names the wrong setting.
    """
    missing = [k for k in REQUIRED if not cfg.get(k)]
    if missing:
        raise ConfigError(f"missing required setting(s): {', '.join(missing)}")
    for key in ("reference_source", "assembly_source"):
        if cfg[key] not in SOURCES:
            raise ConfigError(f"{key} must be 'ncbi' (download by accession) or 'local' (files on disk)")
    if cfg["reference_source"] == "ncbi":
        if not cfg["reference_genome"]:
            raise ConfigError(
                "reference_source: ncbi needs reference_genome, a RefSeq accession such as GCF_000002655.1"
            )
        if cfg["reference_fasta"] or cfg["reference_gff"]:
            raise ConfigError("reference_fasta / reference_gff are local files: set reference_source: local")
    elif not (cfg["reference_fasta"] and cfg["reference_gff"]):
        raise ConfigError(
            "reference_source: local needs reference_fasta and reference_gff (paths to the "
            "genome FASTA and its GFF3 annotation)"
        )
    if cfg["input_type"] not in ("assemblies", "reads"):
        raise ConfigError("input_type must be 'assemblies' or 'reads'")
    if cfg["input_type"] == "reads":
        _validate_reads(cfg)
    elif cfg["assembly_source"] == "ncbi":
        if cfg["assembly_folder"]:
            raise ConfigError("assembly_folder is a local folder: set assembly_source: local")
    else:
        if not cfg["assembly_folder"]:
            raise ConfigError(
                "assembly_source: local needs assembly_folder, a folder of assembly FASTA files"
            )
        if cfg["assembly_list"]:
            raise ConfigError(
                "with assembly_source: local the assemblies are the files in assembly_folder; "
                "remove assembly_list"
            )
    d = cfg["depth"]
    if not 0 <= d["lower_fraction"] <= d["upper_fraction"] <= 1:
        raise ConfigError("depth: need 0 <= lower_fraction <= upper_fraction <= 1")
    if int(d["merge_distance"]) < 0:
        raise ConfigError("depth.merge_distance must be >= 0")
    for key in ("upstream_genes", "downstream_genes"):
        if int(cfg["flanks"][key]) < 1:
            raise ConfigError(f"flanks.{key} must be >= 1")
    for key in ("interpro", "augustus"):
        if int(cfg[key]["workers"]) < 1:
            raise ConfigError(f"{key}.workers must be >= 1")
    fl = cfg["flanks"]
    for key in ("min_depth_fraction", "min_alignment_fraction", "min_group_fraction"):
        if not 0 <= float(fl[key]) <= 1:
            raise ConfigError(f"flanks.{key} must be between 0 and 1")
    if fl["depth_rule"] not in ("either", "both"):
        raise ConfigError("flanks.depth_rule must be 'either' or 'both'")
    if fl["group_by"] not in ("region", "coverage"):
        raise ConfigError("flanks.group_by must be 'region' or 'coverage'")
    if not 0 < float(fl["group_min_coverage"]) <= 1:
        raise ConfigError("flanks.group_min_coverage must be > 0 and <= 1")
    ins = cfg["insertions"]
    if not isinstance(ins["enabled"], bool):
        raise ConfigError("insertions.enabled must be true or false")
    if int(ins["min_length"]) < 1:
        raise ConfigError("insertions.min_length must be >= 1")
    if not 0 <= float(ins["min_carrier_fraction"]) <= 1:
        raise ConfigError("insertions.min_carrier_fraction must be between 0 and 1")
    if int(ins["max_reference_gene_tries"]) < 1:
        raise ConfigError("insertions.max_reference_gene_tries must be >= 1")
    if int(ins["breakpoint_window"]) < 0:
        raise ConfigError("insertions.breakpoint_window must be >= 0")
    for section in ("augustus", "interpro"):
        value = cfg[section]["extra_args"]
        if value is not None and (not isinstance(value, list) or not all(isinstance(v, str) for v in value)):
            raise ConfigError(f"{section}.extra_args must be a list of strings, e.g. [--genemodel=complete]")


def _validate_reads(cfg: dict) -> None:
    """Check the settings of the reads mode (``input_type: reads``).

    Args:
        cfg: the merged settings.

    Raises:
        ConfigError: with a message that names the wrong setting.
    """
    r = cfg["reads"]
    if not r["samples"]:
        raise ConfigError("input_type: reads needs reads.samples, a TSV with the columns sample, r1, r2")
    if r["ploidy"] not in (1, 2):
        raise ConfigError("reads.ploidy must be 1 or 2")
    if r["aligner"] not in ("bwa-mem2", "minimap2"):
        raise ConfigError("reads.aligner must be 'bwa-mem2' or 'minimap2'")
    if int(r["threads"]) < 1:
        raise ConfigError("reads.threads must be >= 1")
    if not 0 < float(r["max_copy_deviation"]) <= 0.5:
        raise ConfigError("reads.max_copy_deviation must be > 0 and <= 0.5")
    for key in ("min_mapped_fraction", "call_min_fraction"):
        if not 0 <= float(r[key]) <= 1:
            raise ConfigError(f"reads.{key} must be between 0 and 1")
    for key in ("fastp", "mark_duplicates"):
        if not isinstance(r[key], bool):
            raise ConfigError(f"reads.{key} must be true or false")
    if cfg["assembly_folder"] or cfg["assembly_source"] != "ncbi":
        raise ConfigError(
            "input_type: reads takes the samples from reads.samples; remove the assembly settings"
        )


def config_hash(cfg: dict) -> str:
    """Stable hash of the settings, used to tell whether a finished step is still valid.

    Settings that do not change results (numbers of workers and threads) are left out.

    Args:
        cfg: the run settings.

    Returns:
        The first 16 hex digits of a SHA-256 of the settings.
    """
    data = copy.deepcopy(cfg)
    # settings that do not change results
    data.get("interpro", {}).pop("workers", None)
    data.get("augustus", {}).pop("parallel_reference_runs", None)
    data.get("augustus", {}).pop("workers", None)
    data.get("alignment", {}).pop("minimap2_threads", None)
    data.get("reads", {}).pop("threads", None)
    text = json.dumps(data, sort_keys=True, default=str)
    return hashlib.sha256(text.encode()).hexdigest()[:16]


def dump_config(cfg: dict, path: str) -> None:
    """Write the settings to a YAML file (the record of the settings a run used).

    Args:
        cfg: the run settings.
        path: output file; its folder is created.
    """
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        yaml.safe_dump(cfg, fh, sort_keys=False)
