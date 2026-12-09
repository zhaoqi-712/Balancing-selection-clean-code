"""Settings opened in phase 5 (Eric's parameter review, 2026-12-09): their defaults reproduce the thesis
code, other values change only what they should, and bad annotation settings stop the run early."""
import pytest
import yaml

from balsel import augustus, gff, interpro, positions, tools
from balsel.config import ConfigError, default_config, load_config

from test_positions import synthetic_case

REQ = {"species": "sp", "reference_genome": "GCF_1.1", "augustus_species": "sp", "base_path": "/tmp/x"}


def write(tmp_path, data):
    path = tmp_path / "cfg.yml"
    path.write_text(yaml.safe_dump(data))
    return str(path)


# --- configuration ------------------------------------------------------------------------------------

def test_new_defaults_equal_thesis_values():
    cfg = default_config()
    fl = cfg["flanks"]
    assert fl["min_depth_fraction"] == cfg["depth"]["lower_fraction"] == 0.2
    assert fl["depth_rule"] == "either"
    assert fl["min_group_fraction"] == 0.1
    assert cfg["augustus"]["extra_args"] == []
    assert cfg["interpro"]["extra_args"] == ["--goterms"]
    assert "id_label_augustus" not in cfg["annotation"]


def test_min_group_fraction_gives_the_thesis_minimum_for_every_n():
    """Thesis: group minimum = (N x 0.3) / 3. The default 0.1 x N must give the same pass/fail for any count."""
    for n in range(1, 1001):
        old, new = n * 0.3 / 3, n * 0.1
        assert all((k < old) == (k < new) for k in range(n + 1)), n


@pytest.mark.parametrize("override, message", [
    ({"flanks": {"depth_rule": "all"}}, "depth_rule"),
    ({"flanks": {"min_group_fraction": 1.5}}, "min_group_fraction"),
    ({"flanks": {"min_depth_fraction": -0.1}}, "min_depth_fraction"),
    ({"augustus": {"extra_args": "--UTR=on"}}, "augustus.extra_args"),
    ({"interpro": {"extra_args": [1]}}, "interpro.extra_args"),
    ({"annotation": {"id_label_augustus": "gene_id"}}, "id_label_augustus"),
])
def test_bad_values_rejected(tmp_path, override, message):
    with pytest.raises(ConfigError, match=message):
        load_config(write(tmp_path, {**REQ, **override}))


def test_null_extra_args_means_none(tmp_path):
    cfg = load_config(write(tmp_path, {**REQ, "augustus": {"extra_args": None}}))
    assert cfg["augustus"]["extra_args"] == []


# --- flank depth and group size -----------------------------------------------------------------------

def test_flank_depth_rule_both():
    depth = {f"g{i}": {"depth": d} for i, d in enumerate([5, 5, 1, 1])}
    window = {"upstream_position": [{"id": "g0"}, {"id": "g1"}], "downstream_position": [{"id": "g2"}, {"id": "g3"}]}
    assert positions.flank_depth_ok(window, depth, 2.0, "either")
    assert not positions.flank_depth_ok(window, depth, 2.0, "both")
    assert positions.flank_depth_ok(window, depth, 1.0, "both")
    with pytest.raises(ValueError):
        positions.flank_depth_ok(window, depth, 1.0, "any")


def test_flank_settings_change_the_result_only_when_changed(tmp_path):
    accs, ann, gene_data, cand, bam = synthetic_case(tmp_path, 0)
    base = positions.analyze_candidates(cand, ann, gene_data, bam, accs, default_config(), 11)
    assert base, "the synthetic case must keep regions"

    same = default_config()
    same["flanks"].update(min_depth_fraction=0.2, depth_rule="either", min_group_fraction=0.1)
    assert positions.analyze_candidates(cand, ann, gene_data, bam, accs, same, 11) == base

    strict = default_config()
    strict["flanks"]["min_group_fraction"] = 1.0      # each group needs all 11 assemblies: nothing passes
    dropped = []
    assert positions.analyze_candidates(cand, ann, gene_data, bam, accs, strict, 11, dropped) == []
    assert any(d["reason"] == "small allele group" and "minimum 11.00" in d["detail"] for d in dropped)

    high = default_config()
    high["flanks"]["min_depth_fraction"] = 100.0 / 11  # mean flank depth >= 100 is impossible
    dropped = []
    assert positions.analyze_candidates(cand, ann, gene_data, bam, accs, high, 11, dropped) == []
    assert {d["reason"] for d in dropped} <= {"flank depth", "at sequence end"}


# --- annotation checks --------------------------------------------------------------------------------

GFF = ("##gff-version 3\n"
       "chr1\tRefSeq\tregion\t1\t1000\t.\t+\t.\tID=chr1\n"
       "chr1\tRefSeq\tmRNA\t10\t200\t.\t+\t.\tID=rna-1;locus_tag=AF_1\n"
       "chr1\tRefSeq\tmRNA\t300\t500\t.\t-\t.\tID=rna-2;locus_tag=AF_2\n")


def test_missing_feature_type_stops_with_the_types_found(tmp_path):
    src = tmp_path / "ref.gff"
    src.write_text(GFF)
    out = str(tmp_path / "out.gff")
    assert gff.extract_annotations(str(src), out, "mRNA") == out
    with pytest.raises(gff.AnnotationError, match=r"'transcript'.*annotation.type_ref.*mRNA, region"):
        gff.extract_annotations(str(src), out, "transcript", setting="annotation.type_ref")
    with pytest.raises(gff.AnnotationError, match="annotation.key_words"):
        gff.extract_annotations(str(src), out, "mRNA", key_words=["protein_coding"])


def test_missing_id_attribute_stops(tmp_path):
    src = tmp_path / "ref.gff"
    src.write_text(GFF)
    out = str(tmp_path / "out.gff")
    gff.extract_annotations(str(src), out, "mRNA")
    assert gff.require_attribute(out, "locus_tag", "annotation.id_label_ref") == 2
    with pytest.raises(gff.AnnotationError, match="'gene_id'.*annotation.id_label_ref"):
        gff.require_attribute(out, "gene_id", "annotation.id_label_ref")


# --- extra command-line options -----------------------------------------------------------------------

def test_augustus_extra_args_are_passed(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(tools, "require", lambda *a: None)
    monkeypatch.setattr(tools, "run", lambda cmd, **kw: calls.append(cmd) or open(kw["stdout_path"], "w").close())
    fa = tmp_path / "x.fa"
    fa.write_text(">a\nACGT\n")
    augustus.run_augustus(str(fa), "sp", gff3=True)
    augustus.run_augustus(str(fa), "sp", gff3=False, extra_args=["--genemodel=complete"])
    assert calls[0] == ["augustus", "--species=sp", "--gff3=on", str(fa)]
    assert calls[1] == ["augustus", "--species=sp", "--gff3=off", "--genemodel=complete", str(fa)]


def test_interproscan_default_command_unchanged(tmp_path, monkeypatch):
    calls = []

    class Done:
        returncode = 0

    monkeypatch.setattr(tools, "run", lambda cmd, **kw: calls.append(cmd) or Done())
    ip = default_config()["interpro"]
    interpro.interproscan("p.fasta", str(tmp_path / "out"), ip["applications"], str(tmp_path), ip["extra_args"])
    interpro.interproscan("p.fasta", str(tmp_path / "out2"), ["Pfam"], str(tmp_path), ["--goterms", "-dp"])
    # the thesis command (load_clinker_csv.py:476)
    assert calls[0] == ["interproscan.sh", "-f", "tsv", "-t", "p", "-i", "p.fasta", "--goterms",
                        "-appl", "Pfam", "-b", str(tmp_path / "out")]
    assert calls[1][7:9] == ["--goterms", "-dp"]
