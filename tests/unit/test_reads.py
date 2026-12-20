"""Reads mode (input_type: reads, test branch): copy states, their sum, genotypes and the settings."""

import gzip
import os

import numpy as np
import pytest

from balsel import reads
from balsel.config import ConfigError, load_config


def _write_gz(path, lines):
    with gzip.open(path, "wt") as fh:
        fh.write("".join(lines))


def test_copies_haploid_and_diploid():
    assert reads.copies(30, 30, 1) == 1
    assert reads.copies(14, 30, 1) == 0
    assert reads.copies(16, 30, 1) == 1
    assert reads.copies(90, 30, 1) == 1  # capped at ploidy (duplication)
    assert reads.copies(30, 60, 2) == 1  # heterozygous
    assert reads.copies(60, 60, 2) == 2
    assert reads.copies(10, 60, 2) == 0
    assert reads.copies(5, 0, 2) == 0


def test_median_and_states(tmp_path):
    per_base = tmp_path / "s.per-base.bed.gz"
    # 60 bp at depth 30, 30 bp at 0, 10 bp at 15 -> median 30
    _write_gz(per_base, ["c1\t0\t60\t30\n", "c1\t60\t90\t0\n", "c1\t90\t100\t15\n"])
    assert reads.median_depth(str(per_base)) == 30
    out = tmp_path / "s.states.bed.gz"
    stats = reads.write_states(str(per_base), str(out), 30, 1, 0.3)
    assert stats[1] == 70 and stats[0] == 30  # 0.5 rounds up to one copy, and is flagged
    assert stats["ambiguous"] == 10  # depth 15 = half of the median, haploid
    rows = list(reads.read_state_intervals(str(out)))
    assert rows[0] == ("c1", 0, 60, 30, 1)
    assert rows[1][4] == 0


def test_sum_and_base_counts(tmp_path):
    a, b = tmp_path / "a.bed.gz", tmp_path / "b.bed.gz"
    _write_gz(a, ["c1\t0\t5\t30\t1\n", "c1\t5\t10\t0\t0\n"])
    _write_gz(b, ["c1\t0\t10\t30\t1\n"])
    total = reads.sum_copies([str(a), str(b)], {"c1": 10})
    assert total["c1"].tolist() == [2] * 5 + [1] * 5
    out = tmp_path / "depth.txt"
    reads.write_base_counts(total, str(out), chunk=3)
    lines = out.read_text().splitlines()
    assert lines[0] == "c1\t1\t2" and lines[-1] == "c1\t10\t1" and len(lines) == 10


def test_gene_states_and_genotypes(tmp_path):
    states = tmp_path / "s.bed.gz"
    # diploid: bases 1-50 two copies, 51-100 one copy (heterozygous)
    _write_gz(states, ["c1\t0\t50\t60\t2\n", "c1\t50\t100\t30\t1\n"])
    genes = [
        {"id": "g1", "seq_ID": "c1", "start": 1, "end": 40},
        {"id": "g2", "seq_ID": "c1", "start": 61, "end": 100},
        {"id": "g3", "seq_ID": "c1", "start": 31, "end": 70},
    ]
    s = reads.gene_states(str(states), genes, 2)
    assert s["g1"]["frac_2"] == 1 and s["g1"]["mean_depth"] == 60
    assert s["g2"]["frac_1"] == 1
    assert s["g3"]["frac_2"] == pytest.approx(0.5)
    call = lambda g: reads.call_genotype([s[g][f"frac_{k}"] for k in range(3)], 2, 0.8)  # noqa: E731
    assert (call("g1"), call("g2"), call("g3")) == ("RR", "RD", "mixed")
    assert reads.call_genotype([1.0, 0.0], 1, 0.8) == "D"


def test_read_samples(tmp_path):
    (tmp_path / "a_1.fq.gz").write_bytes(b"")
    (tmp_path / "a_2.fq.gz").write_bytes(b"")
    (tmp_path / "b.fq.gz").write_bytes(b"")
    table = tmp_path / "samples.tsv"
    table.write_text("sample\tr1\tr2\na\ta_1.fq.gz\ta_2.fq.gz\nb\tb.fq.gz\t\n")
    samples = reads.read_samples(str(table))
    assert samples[0].r2 == os.path.join(str(tmp_path), "a_2.fq.gz")
    assert samples[1].r2 is None
    table.write_text("sample\tr1\tr2\na\ta_1.fq.gz\t\na\tb.fq.gz\t\n")
    with pytest.raises(ValueError, match="twice"):
        reads.read_samples(str(table))
    table.write_text("sample\tr1\na\tmissing.fq.gz\n")
    with pytest.raises(ValueError, match="not found"):
        reads.read_samples(str(table))


def _reads_config(tmp_path, **reads_settings):
    table = tmp_path / "samples.tsv"
    table.write_text("sample\tr1\n")
    ref = tmp_path / "ref.fna"
    ref.write_text(">c1\nACGT\n")
    gff = tmp_path / "ref.gff"
    gff.write_text("##gff-version 3\n")
    return load_config(
        None,
        {
            "species": "x",
            "augustus_species": "x",
            "base_path": str(tmp_path / "out"),
            "reference_source": "local",
            "reference_fasta": str(ref),
            "reference_gff": str(gff),
            "input_type": "reads",
            "reads": {"samples": str(table), **reads_settings},
        },
    )


def test_config_reads_mode(tmp_path):
    cfg = _reads_config(tmp_path, ploidy=2)
    assert cfg["reads"]["ploidy"] == 2 and cfg["assembly_list"] is None
    with pytest.raises(ConfigError, match="ploidy"):
        _reads_config(tmp_path, ploidy=3)
    with pytest.raises(ConfigError, match="aligner"):
        _reads_config(tmp_path, aligner="bowtie2")


def test_reads_n_is_samples_times_ploidy(tmp_path):
    from balsel.reads_pipeline import ReadsContext

    (tmp_path / "a.fq").write_text("")
    (tmp_path / "b.fq").write_text("")
    cfg = _reads_config(tmp_path, ploidy=2)
    with open(cfg["reads"]["samples"], "w") as fh:
        fh.write("sample\tr1\na\ta.fq\nb\tb.fq\n")
    ctx = ReadsContext(cfg)
    assert ctx.genome_num == 4
    os.makedirs(os.path.dirname(ctx.rpaths.kept_samples))
    with open(ctx.rpaths.kept_samples, "w") as fh:
        fh.write("a\n")
    assert ctx.genome_num == 2
    assert ctx.lower_limit == pytest.approx(0.4)
    assert np.isclose(ctx.upper_limit, 1.6)
