import pytest
import yaml

from balsel.config import ConfigError, config_hash, default_config, load_config

REQ = {"species": "sp", "reference_genome": "GCF_1.1", "augustus_species": "sp", "base_path": "/tmp/x"}


def write(tmp_path, data):
    path = tmp_path / "cfg.yml"
    path.write_text(yaml.safe_dump(data))
    return str(path)


def test_defaults_match_thesis_settings():
    cfg = default_config()
    assert cfg["depth"]["lower_fraction"] == 0.2 and cfg["depth"]["upper_fraction"] == 0.8
    assert cfg["depth"]["merge_distance"] == 2 and cfg["depth"]["min_region_length"] == 200
    assert cfg["candidates"] == {"min_gene_length": 300, "min_overlap": 100, "merge_rank_distance": 2}
    assert cfg["flanks"]["upstream_genes"] == 5 and cfg["flanks"]["min_alignment_fraction"] == 0.3
    assert cfg["extraction"] == {"extend": 5000, "assemblies_visualization": 7, "assemblies_interpro": 15}
    assert cfg["seed"] == 42


def test_load_fills_defaults_and_assembly_list(tmp_path):
    cfg = load_config(write(tmp_path, {**REQ, "depth": {"lower_fraction": 0.25}}))
    assert cfg["depth"]["lower_fraction"] == 0.25
    assert cfg["depth"]["upper_fraction"] == 0.8
    assert cfg["assembly_list"] == "/tmp/x/genome_accessions/sp.txt"


def test_missing_required(tmp_path):
    with pytest.raises(ConfigError, match="species"):
        load_config(write(tmp_path, {k: v for k, v in REQ.items() if k != "species"}))


def test_unknown_key_rejected(tmp_path):
    with pytest.raises(ConfigError, match="depth.lower"):
        load_config(write(tmp_path, {**REQ, "depth": {"lower": 0.1}}))


def test_bad_depth_window(tmp_path):
    with pytest.raises(ConfigError):
        load_config(write(tmp_path, {**REQ, "depth": {"lower_fraction": 0.9, "upper_fraction": 0.5}}))


def test_hash_ignores_worker_count(tmp_path):
    a = load_config(write(tmp_path, REQ))
    b = load_config(write(tmp_path, {**REQ, "interpro": {"workers": 1}}))
    c = load_config(write(tmp_path, {**REQ, "seed": 1}))
    d = load_config(write(tmp_path, {**REQ, "augustus": {"workers": 8}}))
    assert config_hash(a) == config_hash(b) == config_hash(d) != config_hash(c)
