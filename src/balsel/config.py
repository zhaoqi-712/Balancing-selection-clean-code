"""Load and check the YAML run configuration."""
from __future__ import annotations

import copy
import hashlib
import json
import os
from importlib import resources

import yaml

REQUIRED = ("species", "reference_genome", "augustus_species", "base_path")


class ConfigError(ValueError):
    """Raised for a missing or invalid setting."""


def _deep_update(base: dict, new: dict, prefix: str = "") -> dict:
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
    text = resources.files("balsel").joinpath("default_config.yml").read_text(encoding="utf-8")
    return yaml.safe_load(text)


def load_config(path: str | None = None, overrides: dict | None = None) -> dict:
    """Return the default settings updated with the YAML file at ``path`` and ``overrides``."""
    cfg = default_config()
    if path:
        with open(path, encoding="utf-8") as fh:
            user = yaml.safe_load(fh) or {}
        _deep_update(cfg, user)
    if overrides:
        _deep_update(cfg, overrides)
    validate(cfg)
    if not cfg["assembly_list"]:
        cfg["assembly_list"] = os.path.join(cfg["base_path"], "genome_accessions", f"{cfg['species']}.txt")
    # relative paths are relative to the working directory
    cfg["assembly_list"] = os.path.abspath(cfg["assembly_list"])
    for key in ("reference_fasta", "reference_gff"):
        if cfg[key]:
            cfg[key] = os.path.abspath(cfg[key])
            if not os.path.isfile(cfg[key]):
                raise ConfigError(f"{key}: file not found: {cfg[key]}")
    cfg["base_path"] = os.path.abspath(cfg["base_path"])
    return cfg


def validate(cfg: dict) -> None:
    missing = [k for k in REQUIRED if not cfg.get(k)]
    if missing:
        raise ConfigError(f"missing required setting(s): {', '.join(missing)}")
    if bool(cfg.get("reference_fasta")) != bool(cfg.get("reference_gff")):
        raise ConfigError("give reference_fasta and reference_gff together (or neither, to download "
                          "reference_genome from NCBI)")
    d = cfg["depth"]
    if not 0 <= d["lower_fraction"] <= d["upper_fraction"] <= 1:
        raise ConfigError("depth: need 0 <= lower_fraction <= upper_fraction <= 1")
    if int(d["merge_distance"]) < 0:
        raise ConfigError("depth.merge_distance must be >= 0")
    for key in ("upstream_genes", "downstream_genes"):
        if int(cfg["flanks"][key]) < 1:
            raise ConfigError(f"flanks.{key} must be >= 1")
    if int(cfg["interpro"]["workers"]) < 1:
        raise ConfigError("interpro.workers must be >= 1")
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
    for key in ("augustus.extra_args", "interpro.extra_args"):
        section, name = key.split(".")
        value = cfg[section][name]
        if value is None:
            cfg[section][name] = []
        elif not isinstance(value, list) or not all(isinstance(v, str) for v in value):
            raise ConfigError(f"{key} must be a list of strings, e.g. [--genemodel=complete]")


def config_hash(cfg: dict) -> str:
    """Stable hash of the settings, used to tell whether a finished step is still valid."""
    data = copy.deepcopy(cfg)
    # settings that do not change results
    data.get("interpro", {}).pop("workers", None)
    data.get("augustus", {}).pop("parallel_reference_runs", None)
    data.get("alignment", {}).pop("minimap2_threads", None)
    text = json.dumps(data, sort_keys=True, default=str)
    return hashlib.sha256(text.encode()).hexdigest()[:16]


def dump_config(cfg: dict, path: str) -> None:
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        yaml.safe_dump(cfg, fh, sort_keys=False)
