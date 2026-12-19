"""Settings opened in phase 5 (Zhaoqi Leng's parameter review, 2026-12-09): their defaults reproduce the thesis
code, other values change only what they should, and bad annotation settings stop the run early.
"""

import os

import pytest
import yaml
from test_positions import synthetic_case

from balsel import augustus, gff, interpro, positions, tools
from balsel.config import ConfigError, default_config, load_config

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


@pytest.mark.parametrize(
    "override, message",
    [
        ({"flanks": {"depth_rule": "all"}}, "depth_rule"),
        ({"flanks": {"min_group_fraction": 1.5}}, "min_group_fraction"),
        ({"flanks": {"min_depth_fraction": -0.1}}, "min_depth_fraction"),
        ({"augustus": {"extra_args": "--UTR=on"}}, "augustus.extra_args"),
        ({"interpro": {"extra_args": [1]}}, "interpro.extra_args"),
        ({"augustus": {"workers": 0}}, "augustus.workers"),
        ({"annotation": {"id_label_augustus": "gene_id"}}, "id_label_augustus"),
    ],
)
def test_bad_values_rejected(tmp_path, override, message):
    with pytest.raises(ConfigError, match=message):
        load_config(write(tmp_path, {**REQ, **override}))


def test_null_extra_args_means_none(tmp_path):
    cfg = load_config(write(tmp_path, {**REQ, "augustus": {"extra_args": None}}))
    assert cfg["augustus"]["extra_args"] == []


# --- flank depth and group size -----------------------------------------------------------------------


def test_flank_depth_rule_both():
    depth = {f"g{i}": {"depth": d} for i, d in enumerate([5, 5, 1, 1])}
    window = {
        "upstream_position": [{"id": "g0"}, {"id": "g1"}],
        "downstream_position": [{"id": "g2"}, {"id": "g3"}],
    }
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
    strict["flanks"]["min_group_fraction"] = 1.0  # each group needs all 11 assemblies: nothing passes
    dropped = []
    assert positions.analyze_candidates(cand, ann, gene_data, bam, accs, strict, 11, dropped) == []
    assert any(d["reason"] == "small allele group" and "minimum 11.00" in d["detail"] for d in dropped)

    high = default_config()
    high["flanks"]["min_depth_fraction"] = 100.0 / 11  # mean flank depth >= 100 is impossible
    dropped = []
    assert positions.analyze_candidates(cand, ann, gene_data, bam, accs, high, 11, dropped) == []
    assert {d["reason"] for d in dropped} <= {"flank depth", "at sequence end"}


# --- annotation checks --------------------------------------------------------------------------------

GFF = (
    "##gff-version 3\n"
    "chr1\tRefSeq\tregion\t1\t1000\t.\t+\t.\tID=chr1\n"
    "chr1\tRefSeq\tmRNA\t10\t200\t.\t+\t.\tID=rna-1;locus_tag=AF_1\n"
    "chr1\tRefSeq\tmRNA\t300\t500\t.\t-\t.\tID=rna-2;locus_tag=AF_2\n"
)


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


def test_parallel_augustus_runs_every_file_once(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(tools, "require", lambda *a: None)
    monkeypatch.setattr(
        tools, "run", lambda cmd, **kw: calls.append(cmd[-1]) or open(kw["stdout_path"], "w").close()
    )
    for region in ("r1", "r2"):
        (tmp_path / region).mkdir()
        for i in range(5):
            (tmp_path / region / f"s{i}.fa").write_text(">a\nACGT\n")
    augustus.annotate_directory(str(tmp_path), "sp", workers=4)
    expected = sorted(str(tmp_path / r / f"s{i}.fa") for r in ("r1", "r2") for i in range(5))
    assert sorted(calls) == expected
    assert sorted(p.name for p in tmp_path.glob("r*/*.gff3")) == sorted(
        f"s{i}.gff3" for i in range(5) for _ in "12"
    )


# --- extra command-line options -----------------------------------------------------------------------


def test_augustus_extra_args_are_passed(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(tools, "require", lambda *a: None)
    monkeypatch.setattr(
        tools, "run", lambda cmd, **kw: calls.append(cmd) or open(kw["stdout_path"], "w").close()
    )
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
    interpro.interproscan(
        "p.fasta", str(tmp_path / "out"), ip["applications"], str(tmp_path), ip["extra_args"]
    )
    interpro.interproscan("p.fasta", str(tmp_path / "out2"), ["Pfam"], str(tmp_path), ["--goterms", "-dp"])
    # the thesis command (load_clinker_csv.py:476)
    assert calls[0] == [
        "interproscan.sh",
        "-f",
        "tsv",
        "-t",
        "p",
        "-i",
        "p.fasta",
        "--goterms",
        "-appl",
        "Pfam",
        "-b",
        str(tmp_path / "out"),
    ]
    assert calls[1][7:9] == ["--goterms", "-dp"]


# --- local reference genome and annotation (Zhaoqi Leng, 2026-12-09) -----------------------------------------

FASTA = ">NC_1.1 chromosome 1\nACGTACGTAC\n>NC_2.1\nACGT\n"
LOCAL_GFF = (
    "##gff-version 3\n"
    "NC_1.1\tmaker\tmRNA\t1\t9\t.\t+\t.\tID=AF_1-T;Parent=AF_1;gene=AF_1\n"
    "NC_1.1\tmaker\tCDS\t1\t9\t.\t+\t0\tID=cds1;Parent=AF_1-T;gene=AF_1;protein=P1\n"
)


def local_files(tmp_path, gff_text=LOCAL_GFF):
    fasta, gff_file = tmp_path / "ref.fa", tmp_path / "ref.gff3"
    fasta.write_text(FASTA)
    gff_file.write_text(gff_text)
    return fasta, gff_file


def test_local_reference_config(tmp_path):
    fasta, gff_file = local_files(tmp_path)
    local = {"reference_source": "local", "reference_fasta": str(fasta), "reference_gff": str(gff_file)}
    cfg = load_config(write(tmp_path, {**REQ, **local}))
    assert cfg["reference_fasta"] == str(fasta) and cfg["reference_gff"] == str(gff_file)
    assert cfg["reference_genome"] == REQ["reference_genome"]  # a given name is kept
    no_name = {k: v for k, v in REQ.items() if k != "reference_genome"}
    assert load_config(write(tmp_path, {**no_name, **local}))["reference_genome"] == "local_reference"
    assert load_config(write(tmp_path, REQ))["reference_fasta"] is None
    # local files without reference_source: local, and a local source without both files
    with pytest.raises(ConfigError, match="set reference_source: local"):
        load_config(write(tmp_path, {**REQ, "reference_fasta": str(fasta), "reference_gff": str(gff_file)}))
    with pytest.raises(ConfigError, match="needs reference_fasta and reference_gff"):
        load_config(write(tmp_path, {**REQ, "reference_source": "local", "reference_fasta": str(fasta)}))
    with pytest.raises(ConfigError, match="needs reference_genome"):
        load_config(write(tmp_path, no_name))
    with pytest.raises(ConfigError, match="not found"):
        load_config(write(tmp_path, {**REQ, **local, "reference_gff": "/nope.gff3"}))
    with pytest.raises(ConfigError, match="'ncbi'"):
        load_config(write(tmp_path, {**REQ, "reference_source": "file"}))


def test_copy_reference_uses_download_names(tmp_path):
    from balsel import download

    fasta, gff_file = local_files(tmp_path)
    out = tmp_path / "ref_dir"
    got = download.copy_reference("myref", str(fasta), str(gff_file), str(out))
    assert got == (str(out / "myref_genomic.fna"), str(out / "myref_genomic.gff"))
    assert (out / "myref_genomic.fna").read_text() == FASTA
    bad = tmp_path / "bad.gff3"
    bad.write_text(LOCAL_GFF.replace("NC_1.1", "chr1"))
    with pytest.raises(RuntimeError, match="names none of the sequences"):
        download.copy_reference("myref", str(fasta), str(bad), str(out))


def test_download_fingerprint_unchanged_without_local_files(tmp_path):
    """Runs made before reference_fasta/reference_gff existed must not redo the download step."""
    from balsel import pipeline

    acc = tmp_path / "acc.txt"
    acc.write_text("GCA_1.1\n")
    cfg = load_config(write(tmp_path, {**REQ, "assembly_list": str(acc)}))
    step = pipeline.STEPS[0]
    old = pipeline.Step(
        step.name, step.description, step.func, step.outputs, ["species", "reference_genome", "assembly_list"]
    )
    assert pipeline.step_fingerprint(step, cfg, version=1) == pipeline.step_fingerprint(old, cfg, version=1)

    fasta, gff_file = local_files(tmp_path)
    cfg_local = load_config(
        write(
            tmp_path,
            {
                **REQ,
                "assembly_list": str(acc),
                "reference_source": "local",
                "reference_fasta": str(fasta),
                "reference_gff": str(gff_file),
            },
        )
    )
    moved = tmp_path / "moved"
    moved.mkdir()
    cfg_moved = dict(cfg_local, reference_fasta=str(moved / "ref.fa"), reference_gff=str(moved / "ref.gff3"))
    (moved / "ref.fa").write_text(FASTA)
    (moved / "ref.gff3").write_text(LOCAL_GFF)
    fp = pipeline.step_fingerprint(step, cfg_local)
    assert fp != pipeline.step_fingerprint(step, cfg)
    assert fp == pipeline.step_fingerprint(step, cfg_moved)  # same content, other folder
    (moved / "ref.gff3").write_text(LOCAL_GFF + "NC_2.1\tmaker\tmRNA\t1\t3\t.\t+\t.\tID=x;gene=x\n")
    assert fp != pipeline.step_fingerprint(step, cfg_moved)  # content changed


def test_id_table_with_other_attribute_names(tmp_path):
    _, gff_file = local_files(tmp_path)
    out = tmp_path / "ids.csv"
    gff.create_id_table(str(gff_file), str(out), id_label="gene", protein_label="protein")
    assert out.read_text().splitlines() == ["protein_id,gene_id,mrna_id", "P1,AF_1,AF_1-T"]
    with pytest.raises(gff.AnnotationError, match="annotation.protein_id_label"):
        gff.create_id_table(str(gff_file), str(out), id_label="gene", protein_label="protein_id")


def test_id_table_ncbi_parent_unchanged(tmp_path):
    ncbi = tmp_path / "ncbi.gff"
    ncbi.write_text(
        "NC_1.1\tRefSeq\tCDS\t1\t9\t.\t+\t0\tID=cds-XP_1.1;Parent=rna-XM_1.1;"
        "locus_tag=AFUA_1G00100;protein_id=XP_1.1\n"
    )
    out = tmp_path / "ids.csv"
    gff.create_id_table(str(ncbi), str(out))
    assert out.read_text().splitlines()[1] == "XP_1.1,AFUA_1G00100,XM_1.1"


# --- reference group by coverage (Zhaoqi Leng, 2026-12-09) ---------------------------------------------------


def write_bam(path, reads):
    """reads: (query name, 0-based reference start, length) on "chr1" (10 kb), as simple matches."""
    import pysam

    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 10000}]}
    unsorted = str(path) + ".unsorted.bam"
    with pysam.AlignmentFile(unsorted, "wb", header=header) as out:
        for name, start, length in reads:
            seg = pysam.AlignedSegment()
            seg.query_name, seg.reference_id, seg.reference_start = name, 0, start
            seg.query_sequence = "A" * length
            seg.cigarstring, seg.mapping_quality, seg.flag = f"{length}M", 60, 0
            out.write(seg)
    pysam.sort("-o", str(path), unsorted)
    pysam.index(str(path))
    return str(path)


def test_covered_assemblies_merges_split_alignments(tmp_path):
    bam = write_bam(
        tmp_path / "a.bam",
        [
            ("GCA_1.1_ctg1", 999, 1000),  # whole region 1000-1999 in one piece
            ("GCA_2.1_ctg1", 999, 500),
            ("GCA_2.1_ctg2", 1549, 450),  # split, 950 of 1000 bases
            ("GCA_3.1_ctg1", 999, 600),
            ("GCA_3.1_ctg2", 1299, 300),  # overlapping pieces, 600 bases
            ("GCA_4.1_ctg1", 0, 1100),  # 100 bases of the region
        ],
    )
    assert positions.covered_assemblies(bam, "chr1", 1000, 1999, 0.9) == ["GCA_1.1", "GCA_2.1"]
    assert positions.covered_assemblies(bam, "chr1", 1000, 1999, 0.6) == ["GCA_1.1", "GCA_2.1", "GCA_3.1"]
    # the thesis rule needs one alignment over the whole region: only GCA_1.1
    window = {
        "position": {"seq_ID": "chr1", "start": 1000, "end": 1999},
        "upstream_position": [],
        "downstream_position": [],
    }
    accs = ["GCA_1.1", "GCA_2.1", "GCA_3.1", "GCA_4.1"]
    region = positions.region_alignments(window, bam, accs, 0.9)
    cover = positions.region_alignments(window, bam, accs, 0.9, "coverage", 0.9)
    assert region["position_assembly"]["involved_assembly"] == ["GCA_1.1"]
    assert cover["position_assembly"]["involved_assembly"] == ["GCA_1.1", "GCA_2.1"]
    assert sorted(cover["position_assembly"]["uninvolved_assembly"]) == ["GCA_3.1", "GCA_4.1"]


def test_group_by_coverage_runs_and_default_is_thesis_rule(tmp_path, tmp_path_factory):
    accs, ann, gene_data, cand, bam = synthetic_case(tmp_path, 1)
    base = positions.analyze_candidates(cand, ann, gene_data, bam, accs, default_config(), 11)
    explicit = default_config()
    explicit["flanks"].update(group_by="region", group_min_coverage=0.9)
    assert positions.analyze_candidates(cand, ann, gene_data, bam, accs, explicit, 11) == base
    cov = default_config()
    cov["flanks"]["group_by"] = "coverage"
    dropped = []
    kept = positions.analyze_candidates(cand, ann, gene_data, bam, accs, cov, 11, dropped)
    assert len(kept) + len(dropped) == len(cand["chr1"])


@pytest.mark.parametrize("override", [{"group_by": "genes"}, {"group_min_coverage": 0}])
def test_bad_group_settings(tmp_path, override):
    with pytest.raises(ConfigError, match="group_"):
        load_config(write(tmp_path, {**REQ, "flanks": override}))


# --- clinker reference annotation follows annotation.type_ref ----------------------------------------


def _reference_region_types(tmp_path, gff_text, transcript_type):
    from balsel.gff import read_gff
    from balsel.sequences import extract_reference_region

    tmp_path.mkdir()
    fasta = tmp_path / "ref.fna"
    fasta.write_text(">chr1\n" + "A" * 400 + "\n")
    gff_path = tmp_path / "ref.gff"
    gff_path.write_text(gff_text)
    window = {
        "position": {"seq_ID": "chr1"},
        "upstream_position": [{"start": 50}],
        "downstream_position": [{"end": 300}],
    }
    out = tmp_path / "out"
    extract_reference_region(
        [{"region_name": "r1", "position_info": window}],
        "REF",
        read_gff(str(gff_path)),
        str(out),
        0,
        str(fasta),
        "ref_RefSeq",
        transcript_type=transcript_type,
    )
    lines = (out / "r1" / "r1__REF__chr1__50-200__ref_RefSeq.gff3").read_text().splitlines()[1:]
    return [line.split("\t")[2] for line in lines]


def test_reference_region_renames_type_ref(tmp_path):
    gff_text = (
        "chr1\tRefSeq\tgene\t60\t200\t.\t+\t.\tID=g1;locus_tag=L1\n"
        "chr1\tRefSeq\tmRNA\t60\t200\t.\t+\t.\tID=m1;Parent=g1\n"
        "chr1\tRefSeq\tCDS\t60\t200\t.\t+\t0\tID=c1;Parent=m1\n"
    )
    # default (thesis): mRNA is written as transcript
    assert _reference_region_types(tmp_path / "a", gff_text, "mRNA") == ["gene", "transcript", "CDS"]
    # another annotation whose transcripts are typed "transcript" keeps them as they are
    other = gff_text.replace("\tmRNA\t", "\ttranscript\t")
    assert _reference_region_types(tmp_path / "b", other, "transcript") == ["gene", "transcript", "CDS"]


# --- assembly list counts by content, not by path ------------------------------------------------------


def test_download_fingerprint_ignores_assembly_list_path(tmp_path):
    from balsel import pipeline

    first, second = tmp_path / "a", tmp_path / "b"
    first.mkdir()
    second.mkdir()
    (first / "acc.txt").write_text("GCA_1.1\nGCA_2.1\n")
    (second / "acc.txt").write_text("GCA_1.1\nGCA_2.1\n")
    cfg = load_config(write(tmp_path, {**REQ, "assembly_list": str(first / "acc.txt")}))
    step = pipeline.STEPS[0]
    fp = pipeline.step_fingerprint(step, cfg)
    assert fp == pipeline.step_fingerprint(step, dict(cfg, assembly_list=str(second / "acc.txt")))
    (second / "acc.txt").write_text("GCA_1.1\n")
    assert fp != pipeline.step_fingerprint(step, dict(cfg, assembly_list=str(second / "acc.txt")))
    # the legacy hash still depends on the path, as before
    assert pipeline.step_fingerprint(step, cfg, version=1) != fp


def test_resume_accepts_fingerprint_of_earlier_versions(tmp_path):
    import json

    from balsel import pipeline

    acc = tmp_path / "acc.txt"
    acc.write_text("GCA_1.1\n")
    cfg = load_config(write(tmp_path, {**REQ, "assembly_list": str(acc)}))
    ctx = pipeline.Context(cfg)
    step = pipeline.STEPS[0]
    os.makedirs(ctx.paths.state_dir, exist_ok=True)
    for out in step.outputs(ctx.paths):
        os.makedirs(os.path.dirname(out), exist_ok=True)
        open(out, "w").close()
    state = os.path.join(ctx.paths.state_dir, f"{step.name}.json")
    for fingerprint, expected in [
        (pipeline.step_fingerprint(step, cfg, version=1), True),
        (pipeline.step_fingerprint(step, cfg), True),
        ("0" * 16, False),
    ]:
        with open(state, "w") as fh:
            json.dump({"step": step.name, "fingerprint": fingerprint}, fh)
        assert pipeline.step_is_current(step, ctx)[0] is expected


# Fingerprints that earlier versions wrote for one config, computed with those versions (git worktree of
# 7b418dd and 70ce73b). The assembly_list path was part of them, so the config uses a fixed path.
FP_BASE = "/tmp/balsel-fingerprint-test"
EARLIER_FINGERPRINTS = {
    "7b418dd (phase 3 and 4 runs)": {
        "download": "2f43161d9bacbd59",
        "align": "9e03b492049e77fe",
        "annotate_reference": "3b84ca9acc89c17a",
        "depth": "a845d4ca59595322",
        "regions": "fda658e21c8f22c3",
        "tables": "44136fa355b3678a",
        "sequences": "2183262701ebfe20",
        "clinker_plots": "38282bfd6711e4d3",
        "interpro_sequences": "2183262701ebfe20",
        "clinker_data": "c4c59e794173bd85",
        "interpro": "accea5bda7ea3ddd",
    },
    "70ce73b (phase 5 check)": {
        "download": "2f43161d9bacbd59",
        "align": "9e03b492049e77fe",
        "annotate_reference": "7b390b06f8cb63d6",
        "depth": "a845d4ca59595322",
        "regions": "bfb521596c6ef6be",
        "tables": "44136fa355b3678a",
        "sequences": "beaf0326e7b3738f",
        "clinker_plots": "38282bfd6711e4d3",
        "interpro_sequences": "beaf0326e7b3738f",
        "clinker_data": "c4c59e794173bd85",
        "interpro": "3c52aecd5db4103e",
    },
}


@pytest.mark.parametrize("version", sorted(EARLIER_FINGERPRINTS))
def test_runs_of_earlier_versions_are_not_redone(version):
    import json

    from balsel import pipeline

    os.makedirs(f"{FP_BASE}/genome_accessions", exist_ok=True)
    with open(f"{FP_BASE}/genome_accessions/sp.txt", "w") as fh:
        fh.write("GCA_000001.1\nGCA_000002.1\n")
    with open(f"{FP_BASE}/c.yml", "w") as fh:
        fh.write(
            f"species: sp\naugustus_species: aspergillus_fumigatus\nbase_path: {FP_BASE}\n"
            "reference_genome: GCF_000002655.1\n"
        )
    cfg = load_config(f"{FP_BASE}/c.yml")
    ctx = pipeline.Context(cfg)
    os.makedirs(ctx.paths.state_dir, exist_ok=True)
    earlier_steps = [s for s in pipeline.STEPS if s.name in EARLIER_FINGERPRINTS[version]]
    for step in earlier_steps:
        for out in step.outputs(ctx.paths):
            os.makedirs(os.path.dirname(out), exist_ok=True)
            if not os.path.exists(out):
                open(out, "w").close()
        with open(os.path.join(ctx.paths.state_dir, f"{step.name}.json"), "w") as fh:
            json.dump({"step": step.name, "fingerprint": EARLIER_FINGERPRINTS[version][step.name]}, fh)
        assert pipeline.step_is_current(step, ctx) == (True, "done"), step.name
    # a run updates the states to the current fingerprints (nothing reruns), so a later run from another
    # folder, where the assembly_list path differs, still finds every step done
    # (the insertion steps did not exist then and are off by default)
    report = dict(pipeline.run_pipeline(cfg))
    assert {report[s.name] for s in earlier_steps} == {"skipped"}
    assert {status for name, status in report.items() if name.startswith("insertion")} == {"disabled"}
    for step in earlier_steps:
        with open(os.path.join(ctx.paths.state_dir, f"{step.name}.json")) as fh:
            assert json.load(fh)["fingerprint"] == pipeline.step_fingerprint(step, cfg)
    # a changed setting is still noticed
    changed = load_config(f"{FP_BASE}/c.yml")
    changed["flanks"]["group_by"] = "coverage"
    regions = pipeline.STEPS[pipeline.STEP_NAMES.index("regions")]
    assert pipeline.step_is_current(regions, pipeline.Context(changed))[0] is False


# --- local assemblies (assembly_source: local) -------------------------------------------------------


def local_assembly_folder(tmp_path):
    import gzip

    folder = tmp_path / "my_assemblies"
    folder.mkdir()
    (folder / "strain_B.fasta").write_text(">contig1 strain B\nACGTACGT\n>contig2\nGGGG\n")
    with gzip.open(folder / "strain_A.fna.gz", "wt") as fh:
        fh.write(">scaffold_1\nTTTTAAAA\n")
    (folder / "notes.txt").write_text("not a genome\n")
    return folder


def test_local_assembly_config(tmp_path):
    folder = local_assembly_folder(tmp_path)
    cfg = load_config(write(tmp_path, {**REQ, "assembly_source": "local", "assembly_folder": str(folder)}))
    assert cfg["assembly_folder"] == str(folder)
    assert cfg["assembly_list"] == "/tmp/x/sp/genome_accessions/local_assemblies.txt"
    with pytest.raises(ConfigError, match="needs assembly_folder"):
        load_config(write(tmp_path, {**REQ, "assembly_source": "local"}))
    with pytest.raises(ConfigError, match="remove assembly_list"):
        load_config(
            write(
                tmp_path,
                {
                    **REQ,
                    "assembly_source": "local",
                    "assembly_folder": str(folder),
                    "assembly_list": "acc.txt",
                },
            )
        )
    with pytest.raises(ConfigError, match="set assembly_source: local"):
        load_config(write(tmp_path, {**REQ, "assembly_folder": str(folder)}))
    with pytest.raises(ConfigError, match="folder not found"):
        load_config(write(tmp_path, {**REQ, "assembly_source": "local", "assembly_folder": "/nope"}))


def test_local_assemblies_get_ids_and_download_names(tmp_path):
    from balsel import download

    folder = local_assembly_folder(tmp_path)
    list_path, table = tmp_path / "out" / "local.txt", tmp_path / "out" / "local.tsv"
    pairs = download.write_local_assembly_list(str(folder), str(list_path), str(table))
    # sorted by file name; non-FASTA files ignored
    assert [(a, os.path.basename(f)) for a, f in pairs] == [
        ("LOC_000001.1", "strain_A.fna.gz"),
        ("LOC_000002.1", "strain_B.fasta"),
    ]
    assert list_path.read_text() == "LOC_000001.1\nLOC_000002.1\n"
    assert table.read_text().splitlines()[1] == "LOC_000001.1\tstrain_A.fna.gz"
    out = tmp_path / "genome_assemblies"
    download.copy_local_assemblies(str(folder), str(out))
    # .gz is unpacked; headers get the "<ID>_" prefix, so the BAM read names parse to the ID
    assert (out / "LOC_000001.1_genomic.fna").read_text() == ">LOC_000001.1_scaffold_1\nTTTTAAAA\n"
    b = (out / "LOC_000002.1_genomic.fna").read_text()
    assert b.startswith(">LOC_000002.1_contig1 strain B\n") and ">LOC_000002.1_contig2\n" in b
    name = ">LOC_000002.1_contig1".lstrip(">").split("_")
    assert f"{name[0]}_{name[1]}" == "LOC_000002.1"
    assert download.assembly_files(str(list_path), str(out)) == [
        str(out / "LOC_000001.1_genomic.fna"),
        str(out / "LOC_000002.1_genomic.fna"),
    ]
    empty = tmp_path / "empty"
    empty.mkdir()
    with pytest.raises(RuntimeError, match="no FASTA files"):
        download.write_local_assembly_list(str(empty), str(list_path), str(table))


def test_download_step_with_local_reference_and_assemblies(tmp_path):
    """The whole download step without network: both inputs local; a second run skips it."""
    from balsel import pipeline

    folder = local_assembly_folder(tmp_path)
    fasta, gff_file = local_files(tmp_path)
    no_name = {k: v for k, v in REQ.items() if k != "reference_genome"}
    cfg = load_config(
        write(
            tmp_path,
            {
                **no_name,
                "base_path": str(tmp_path / "runs"),
                "reference_source": "local",
                "reference_fasta": str(fasta),
                "reference_gff": str(gff_file),
                "assembly_source": "local",
                "assembly_folder": str(folder),
            },
        )
    )
    report = dict(pipeline.run_pipeline(cfg, to_step="download"))
    assert report["download"] == "ran"
    main = tmp_path / "runs" / "sp"
    assert (main / "reference_genome" / "local_reference_genomic.fna").read_text() == FASTA
    assert sorted(os.listdir(main / "genome_assemblies")) == [
        "LOC_000001.1_genomic.fna",
        "LOC_000002.1_genomic.fna",
    ]
    assert pipeline.Context(cfg).genome_num == 2
    assert dict(pipeline.run_pipeline(cfg, to_step="download"))["download"] == "skipped"
    # a new file in the folder is a change of input
    (folder / "strain_C.fa").write_text(">c\nAAAA\n")
    assert dict(pipeline.run_pipeline(cfg, to_step="download", dry_run=True))["download"] != "skipped"
