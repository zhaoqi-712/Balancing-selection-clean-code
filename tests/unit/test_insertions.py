"""insertions.py: insertion breakpoints, sites, reference counts and the flank analysis, on a synthetic BAM.

Reference chr1 (40 kb) with genes g1..g20 at 1000, 2000, ... (500 bp each). An insertion site lies after
base 10750, between g10 and g11. Ten assemblies:
- R1-R3: the reference allele (one alignment through the site);
- S1-S3: a 2 kb insertion, contig split into two alignments (forward strand);
- V1: the same insertion on the reverse strand;
- C1-C2: a 1.5 kb insertion inside one alignment (CIGAR I), a second insertion haplotype;
- B1: contig ends at the site (cannot be told apart; not a reference assembly).
"""

import json
import os
from pathlib import Path

import pysam
import pytest
from balsel_helpers import make_annotation

from balsel import insertions
from balsel.config import default_config
from balsel.paths import Paths

REF_LEN = 40000
SITE = 10750
END = 30000


def acc(label):
    return f"GCA_{label}.1"


def segment(name, start, cigar, reverse=False):
    read = pysam.AlignedSegment()
    read.query_name = name
    qlen = sum(n for op, n in cigar if op in (0, 1, 4))
    read.query_sequence = "A" * qlen
    read.flag = 16 if reverse else 0
    read.reference_id = 0
    read.reference_start = start
    read.mapping_quality = 60
    read.cigartuples = cigar
    return read


def synthetic_reads():
    reads = []
    left, right = SITE, END - SITE
    for i in range(1, 4):
        reads.append(segment(f"{acc(f'R{i}')}_ASM_CTG1", 0, [(0, END)]))
    for i in range(1, 4):
        name = f"{acc(f'S{i}')}_ASM_CTG1"
        reads.append(segment(name, 0, [(0, left), (4, 2000 + right)]))
        sup = segment(name, SITE, [(5, left + 2000), (0, right)])
        sup.flag |= 2048
        reads.append(sup)
    # reverse strand: the stored read is the reverse complement of the contig, in reference order
    name = f"{acc('V1')}_ASM_CTG1"
    reads.append(segment(name, 0, [(0, left), (4, 2000 + right)], reverse=True))
    sup = segment(name, SITE, [(5, left + 2000), (0, right)], reverse=True)
    sup.flag |= 2048
    reads.append(sup)
    for i in range(1, 3):
        reads.append(segment(f"{acc(f'C{i}')}_ASM_CTG1", 0, [(0, left), (1, 1500), (0, right)]))
    reads.append(segment(f"{acc('B1')}_ASM_CTG1", 0, [(0, left), (4, 3000)]))
    return reads


ALL = [acc(x) for x in ("R1", "R2", "R3", "S1", "S2", "S3", "V1", "C1", "C2", "B1")]


def write_bam(path, reads):
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": REF_LEN}]}
    reads = sorted(reads, key=lambda r: r.reference_start)
    with pysam.AlignmentFile(str(path), "wb", header=header) as bam:
        for r in reads:
            bam.write(r)
    pysam.index(str(path))
    return str(path)


@pytest.fixture
def bam(tmp_path):
    return write_bam(tmp_path / "ins.bam", synthetic_reads())


def test_scan_finds_split_reverse_and_cigar_insertions(bam):
    events = insertions.scan_insertions(bam, 200, 50)
    found = {(e.accession, e.pos, e.length, e.kind) for e in events}
    for i in range(1, 4):
        assert (acc(f"S{i}"), SITE, 2000, "split") in found
    assert (acc("V1"), SITE, 2000, "split") in found
    assert (acc("C1"), SITE, 1500, "cigar") in found
    assert len(events) == 6  # no event for the reference assemblies or the broken contig


def test_short_insertions_are_ignored(bam):
    assert {e.accession for e in insertions.scan_insertions(bam, 1600, 50)} == {
        acc("S1"),
        acc("S2"),
        acc("S3"),
        acc("V1"),
    }


def test_site_counts_reference_assemblies(bam, tmp_path):
    sites = insertions.scan(bam, str(tmp_path / "bp.txt"), str(tmp_path / "sites.tsv"), 200, 50)
    assert len(sites) == 1
    site = sites[0]
    assert site.reference == [acc("R1"), acc("R2"), acc("R3")]
    assert len(site.insertion) == 6
    assert site.lengths() == [1500, 1500, 2000, 2000, 2000, 2000]  # two insertion haplotypes
    with open(tmp_path / "bp.txt") as fh:
        assert fh.read() == f"chr1\t{SITE}\t6\t1500,1500,2000,2000,2000,2000\n"
    read = insertions.read_sites(str(tmp_path / "sites.tsv"))[0]
    assert read.reference == site.reference and read.row["reference_assemblies"] == "3"


def test_breakpoints_within_window_are_one_site():
    e = [insertions.Event("A_1", "chr1", p, 500, "split", "c") for p in (100, 130, 175, 400)]
    sites = insertions.cluster_sites(e, 50)
    assert [(s.start, s.end, len(s.events)) for s in sites] == [(100, 175, 3), (400, 400, 1)]


def gene_depth(ann, depth=10.0):
    return [{"id": g["id"], "depth": depth} for g in ann["chr1"]]


def run_analysis(bam, tmp_path, cfg=None):
    cfg = cfg or default_config()
    sites = insertions.scan(bam, str(tmp_path / "bp.txt"), str(tmp_path / "sites.tsv"), 200, 50)
    ann = make_annotation()
    candidates = insertions.candidate_sites(sites, 0.2 * 10, 0.8 * 10)
    dropped = []
    summary = insertions.analyze_sites(candidates, ann, gene_depth(ann), bam, ALL, cfg, 10, dropped)
    return summary, dropped


def test_site_between_genes_is_kept_with_both_groups(bam, tmp_path):
    summary, dropped = run_analysis(bam, tmp_path)
    assert dropped == []
    assert len(summary) == 1
    item = summary[0]
    assert item["region_name"] == "g10.t1-g11.t1"
    window = item["position_info"]
    assert [g["id"] for g in window["upstream_position"]] == [f"g{i}.t1" for i in range(6, 11)]
    assert [g["id"] for g in window["downstream_position"]] == [f"g{i}.t1" for i in range(11, 16)]
    loci = item["up_down_loci"]
    assert sorted(loci["ref_up_down_loci"]) == [acc("R1"), acc("R2"), acc("R3")]
    # all six insertion carriers, both haplotypes; the broken contig has no downstream anchor
    assert sorted(loci["diver_up_down_loci"]) == sorted(acc(x) for x in ("S1", "S2", "S3", "V1", "C1", "C2"))
    s1 = loci["diver_up_down_loci"][acc("S1")]
    assert s1["read_interval"] - s1["ref_interval"] == 2000


def test_site_outside_depth_window_is_not_a_candidate(tmp_path):
    reads = [r for r in synthetic_reads() if not r.query_name.startswith(("GCA_R2", "GCA_R3"))]
    bam = write_bam(tmp_path / "few.bam", reads)
    sites = insertions.scan(bam, str(tmp_path / "bp.txt"), str(tmp_path / "sites.tsv"), 200, 50)
    assert len(sites[0].reference) == 1
    assert insertions.candidate_sites(sites, 2, 8) == []


def test_site_inside_gene_uses_the_gene_as_region():
    ann = make_annotation()
    site = insertions.Site("chr1", 10200, 10210)
    name, window = insertions.site_window(site, ann, 5, 5, "mRNA")
    assert name == "g10.t1"
    assert window["position"] == {"seq_ID": "chr1", "start": 10000, "end": 10500}
    assert window["upstream_position"][-1]["id"] == "g9.t1"
    assert window["downstream_position"][0]["id"] == "g11.t1"


def test_insertion_outputs_have_their_own_folder():
    cfg = default_config()
    cfg.update(species="sp", base_path="/b", reference_genome="R")
    p = Paths.from_config(cfg)
    q = p.insertion()
    assert q.bam == p.bam and q.gene_depth == p.gene_depth and q.ref_assembly == p.ref_assembly
    for name in (
        "summary_json",
        "results",
        "final_candidates_xlsx",
        "seq_visualization",
        "clinker_results",
        "seq_interpro",
        "interpro_xlsx",
        "protein_dir",
        "state_dir",
        "statistics",
        "dropped_regions_tsv",
    ):
        assert getattr(q, name).startswith("/b/sp/insertions/"), name
        assert getattr(q, name) != getattr(p, name)
    assert os.path.basename(q.final_candidates_xlsx) == "sp_final_insertions.xlsx"


def test_insertion_steps_write_to_their_own_folder(tmp_path):
    """Steps insertion_sites, insertion_regions and insertion_tables on the synthetic BAM, with the
    reference files a run would have; the depth result folders are not touched.
    """
    from balsel import pipeline
    from balsel.config import load_config

    base = tmp_path / "run"
    (base / "genome_accessions").mkdir(parents=True)
    (base / "genome_accessions" / "sp.txt").write_text("\n".join(ALL) + "\n")
    (tmp_path / "c.yml").write_text(
        f"species: sp\naugustus_species: x\nbase_path: {base}\n"
        "reference_genome: GCF_1.1\ninsertions: {enabled: true}\n"
    )
    cfg = load_config(str(tmp_path / "c.yml"))
    ctx = pipeline.Context(cfg)
    p = ctx.paths
    for d in (p.ref_dir, p.bam_dir, p.depth_dir):
        os.makedirs(d, exist_ok=True)
    write_bam(p.bam, synthetic_reads())
    genes = make_annotation()["chr1"]
    with (
        open(p.gff_refseq, "w") as ref,
        open(p.gff_refseq_filtered, "w") as mrna,
        open(p.gff_augustus_filtered, "w") as aug,
        open(p.gene_depth, "w") as dep,
    ):
        for n, g in enumerate(genes, 1):
            tag = f"TST_{n:05d}"
            ref.write(
                f"chr1\tRefSeq\tCDS\t{g['start']}\t{g['end']}\t.\t+\t0\tID=cds-XP_{n}.1;Parent=rna-XM_{n}.1;"
                f"locus_tag={tag};protein_id=XP_{n}.1\n"
            )
            mrna.write(
                f"chr1\tRefSeq\tmRNA\t{g['start']}\t{g['end']}\t.\t+\t.\tID=rna-XM_{n}.1;locus_tag={tag}\n"
            )
            aug.write(f"chr1\tAUGUSTUS\ttranscript\t{g['start']}\t{g['end']}\t0.9\t+\t.\tg{n}.t1\n")
            dep.write(
                f"chr1\tAUGUSTUS\ttranscript\t{g['start']}\t{g['end']}\t0.9\t+\t.\tg{n}.t1\t10.0\t501\n"
            )
    with open(p.ref_fai, "w") as fh:
        fh.write(f"chr1\t{REF_LEN}\t6\t{REF_LEN}\t{REF_LEN + 1}\n")

    for name in ("insertion_sites", "insertion_regions", "insertion_tables"):
        step = pipeline.STEPS[pipeline.STEP_NAMES.index(name)]
        assert step.enabled(cfg)
        step.func(ctx)
        assert all(os.path.exists(o) for o in step.outputs(p)), name

    import pandas as pd

    q = p.insertion()
    table = pd.read_excel(q.final_candidates_xlsx)
    assert list(table["genomic_region"]) == ["g10.t1-g11.t1"]
    row = table.iloc[0]
    assert (row["reference_assemblies"], row["insertion_assemblies"]) == (3, 6)
    assert (row["ref_group_with_anchors"], row["divergent_group_with_anchors"]) == (3, 6)
    assert row["insertion_carriers_with_anchors"] == 6
    assert row["location"] == "between genes" and row["RefSeq_genes"] == "[]"
    assert row["flanking_genes"] == "['TST_00010', 'TST_00011']"
    summary = json.loads(Path(q.summary_json).read_text())
    assert insertions.regions_between_genes(summary) == ["g10.t1-g11.t1"]
    assert (row["min_insertion_length"], row["max_insertion_length"]) == (1500, 2000)
    assert not os.path.exists(p.results) and not os.path.exists(p.summary_json)
    # the later steps (sequences ... interpro) of the insertion analysis use the insertion folder too
    seq_step = pipeline.STEPS[pipeline.STEP_NAMES.index("insertion_sequences")]
    assert all(o.startswith(os.path.join(p.main, "insertions")) for o in seq_step.outputs(p))
    assert [s.name for s in pipeline.STEPS if s.name.startswith("insertion")] == [
        "insertion_sites",
        "insertion_regions",
        "insertion_tables",
        "insertion_sequences",
        "insertion_clinker_plots",
        "insertion_interpro_sequences",
        "insertion_clinker_data",
        "insertion_interpro",
    ]


def test_insertion_steps_are_off_by_default():
    from balsel import pipeline

    cfg = default_config()
    assert not any(s.enabled(cfg) for s in pipeline.STEPS if s.name.startswith("insertion"))


def test_site_in_refseq_gene_between_augustus_genes_is_in_gene():
    # AUGUSTUS has g10 and g11; a RefSeq gene spans both (AUGUSTUS split it): the site is in a gene
    augustus = make_annotation()
    refseq = {"chr1": [{"seq_ID": "chr1", "start": 10000, "end": 11500, "id": "AFUA_X", "rank": 1}]}
    site = insertions.Site("chr1", SITE, SITE)
    assert insertions.site_location(site, augustus) == "between genes"
    assert insertions.site_location(site, augustus, refseq) == "in gene"
    assert insertions.site_location(insertions.Site("chr1", 10200, 10200), augustus) == "in gene"


def test_site_right_before_gene_start_is_between_genes():
    augustus = {"chr1": [g for g in make_annotation()["chr1"] if g["id"] != "g10.t1"]}
    refseq = {"chr1": [{"seq_ID": "chr1", "start": 10000, "end": 10500, "id": "AFUA_X", "rank": 1}]}
    assert insertions.site_location(insertions.Site("chr1", 9999, 9999), augustus, refseq) == "between genes"
    assert insertions.site_location(insertions.Site("chr1", 10000, 10000), augustus, refseq) == "in gene"


def test_few_insertion_carriers_are_dropped(bam, tmp_path):
    cfg = default_config()
    cfg["insertions"]["min_carrier_fraction"] = 0.7  # 7 of 10 needed, 6 carry the insertion
    summary, dropped = run_analysis(bam, tmp_path, cfg)
    assert summary == []
    assert [d["reason"] for d in dropped] == ["few insertion carriers"]
    cfg["insertions"]["min_carrier_fraction"] = 0.6
    summary, dropped = run_analysis(bam, tmp_path, cfg)
    assert len(summary) == 1 and dropped == []
