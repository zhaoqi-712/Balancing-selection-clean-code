"""tables.py and sequences.py compared with the thesis code on the synthetic case of test_positions."""

import json
import os
import random

import pytest
from test_positions import synthetic_case

from balsel import positions, sequences, tables
from balsel.config import default_config


def summary_via_json(tmp_path, seed):
    accs, ann, gene_data, cand, bam = synthetic_case(tmp_path, seed)
    summary = positions.analyze_candidates(cand, ann, gene_data, bam, accs, default_config(), 11)
    path = tmp_path / "summary.json"
    positions.save_json(summary, str(path))
    return accs, ann, json.loads(path.read_text())


def refseq_annotation(rng, ann):
    """RefSeq-like genes: some match the AUGUSTUS genes, some are larger and contain them."""
    genes = []
    for i, g in enumerate(ann["chr1"]):
        r = rng.random()
        if r < 0.6:
            start, end = g["start"], g["end"]
        elif r < 0.8:
            start, end = g["start"] - rng.randint(1, 900), g["end"] + rng.randint(1, 900)
        else:
            continue
        genes.append({"seq_ID": "chr1", "start": start, "end": end, "id": f"AFUA_{i:05d}", "rank": 0})
    genes.sort(key=lambda x: x["start"])
    return {"chr1": genes}


@pytest.mark.parametrize("seed", range(4))
def test_tables_match_legacy(tmp_path, legacy, seed):
    old = legacy("make_outputs")
    accs, ann, summary = summary_via_json(tmp_path, seed)
    rng = random.Random(100 + seed)
    refseq = refseq_annotation(rng, ann)
    old.find_region_gene(summary, refseq, ann, str(tmp_path / "old.csv"), str(tmp_path / "old.txt"))
    tables.region_genes(summary, refseq, ann, str(tmp_path / "new.csv"), str(tmp_path / "new.txt"))
    # P2-R4 fix: the new lists are the old lists plus the genes that contain the whole region
    import csv as _csv

    with open(tmp_path / "old.csv") as old_fh, open(tmp_path / "new.csv") as new_fh:
        old_rows, new_rows = list(_csv.DictReader(old_fh)), list(_csv.DictReader(new_fh))
    assert [r["genomic_region"] for r in old_rows] == [r["genomic_region"] for r in new_rows]
    by_id = {g["id"]: g for g in refseq["chr1"]}
    for o, n, item in zip(old_rows, new_rows, summary, strict=True):
        pos = item["position_info"]["position"]
        old_genes = [g for g in o["RefSeq_genes"].split("|") if g]
        new_genes = [g for g in n["RefSeq_genes"].split("|") if g]
        extra = [g for g in new_genes if g not in old_genes]
        assert set(old_genes) <= set(new_genes)
        assert all(by_id[g]["start"] < pos["start"] and by_id[g]["end"] > pos["end"] for g in extra)
    all_new = sorted({g for r in new_rows for g in r["RefSeq_genes"].split("|") if g})
    assert (tmp_path / "new.txt").read_text().split() == all_new

    candidate_data = [
        {
            "seq_ID": "chr1",
            "source": "AUGUSTUS",
            "type": "transcript",
            "start": g["start"],
            "end": g["end"],
            "score": ".",
            "strand": "+",
            "phase": ".",
            "id": g["id"],
            "depth": rng.uniform(2.3, 8.7),
            "included_bases": 150,
        }
        for g in ann["chr1"]
        if rng.random() < 0.5
    ]
    cds = {g["id"]: f"XP_{i}" for i, g in enumerate(refseq["chr1"]) if i % 3}
    lengths = {"chr1": 123456}
    assert tables.final_candidates(
        summary, candidate_data, 11, refseq, cds, lengths
    ) == old.find_final_candidates(summary, candidate_data, 11, refseq, cds, lengths)


def write_assemblies(directory, accs, rng, contig_len=150000):
    directory.mkdir(exist_ok=True)
    for acc in accs:
        prefix = f"{acc}_{acc}_ASM1v1_"
        with open(directory / f"{prefix}genomic.fna", "w") as fh:
            for k in range(4):
                seq = "".join(rng.choice("ACGT") for _ in range(contig_len))
                fh.write(f">{prefix}CTG{k}.1 synthetic\n{seq}\n")


@pytest.mark.parametrize("seed", range(3))
def test_group_extraction_matches_legacy(tmp_path, legacy, seed):
    old = legacy("make_outputs")
    accs, ann, summary = summary_via_json(tmp_path, seed)
    asm_dir = tmp_path / "asm"
    write_assemblies(asm_dir, accs, random.Random(seed))
    out_old, out_new = tmp_path / "old", tmp_path / "new"
    random.seed(42)
    old.find_allele_sequence_inbetween("GCF_1.1", str(asm_dir), summary, str(out_old), 5000, 3)
    state_old = random.getstate()
    random.seed(42)
    for item in summary:
        loci = item["up_down_loci"]
        sequences.extract_group(
            loci["ref_up_down_loci"],
            item["region_name"],
            "ref_allele",
            str(asm_dir),
            str(out_new),
            5000,
            3,
            ["GCF_1.1"],
        )
        sequences.extract_group(
            loci["diver_up_down_loci"],
            item["region_name"],
            "diver_allele",
            str(asm_dir),
            str(out_new),
            5000,
            3,
            ["GCF_1.1"],
        )
    assert random.getstate() == state_old

    def tree(root):
        return {
            os.path.relpath(os.path.join(d, f), root): open(os.path.join(d, f)).read()
            for d, _, files in os.walk(root)
            for f in files
        }

    t_old, t_new = tree(out_old), tree(out_new)
    assert t_old and t_old == t_new


def test_random_select_matches_legacy(legacy):
    old = legacy("analyze_position")
    info = {f"GCA_{i}.1": {"x": i} for i in range(12)}
    for n, exclude in ((3, []), (5, ["GCA_1.1", "GCA_7.1"]), (20, ["GCA_2.1"]), (3, list(info))):
        random.seed(5)
        a = old.random_select_assembly(info, n, exclude)
        random.seed(5)
        assert sequences.random_select(info, n, exclude) == a


def test_sequence_label():
    assert (
        sequences.sequence_label("GCA_1.1_GCA_1.1_ASM1v1_NW_123.1", "/x/GCA_1.1_GCA_1.1_ASM1v1_genomic.fna")
        == "NW_123.1"
    )
    assert sequences.sequence_label("NC_007194.1", "/x/GCF_000002655.1_genomic.fna") == "NC_007194.1"


def test_region_genes_include_gene_that_contains_region(tmp_path):
    summary = [
        {"region_name": "g2.t1", "position_info": {"position": {"seq_ID": "c", "start": 100, "end": 200}}}
    ]
    refseq = {
        "c": [
            {"id": "BIG", "start": 50, "end": 500},
            {"id": "IN", "start": 120, "end": 180},
            {"id": "LEFT", "start": 10, "end": 100},
            {"id": "OUT", "start": 201, "end": 300},
        ]
    }
    aug = {"c": [{"id": "g2.t1", "start": 100, "end": 200}]}
    rows = tables.region_genes(summary, refseq, aug, str(tmp_path / "r.csv"), str(tmp_path / "r.txt"))
    assert rows[0][4] == "BIG|IN|LEFT"
    assert (tmp_path / "r.txt").read_text().split() == ["BIG", "IN", "LEFT"]


def test_dropped_regions_table(tmp_path):
    rows = [
        {
            "genomic_region": "g1.t1",
            "seq_ID": "c",
            "start": 1,
            "end": 9,
            "reason": "at sequence end",
            "detail": "no upstream flank genes",
        }
    ]
    tables.write_dropped_regions(rows, str(tmp_path / "d.tsv"))
    assert (tmp_path / "d.tsv").read_text().splitlines()[
        1
    ] == "g1.t1\tc\t1\t9\tat sequence end\tno upstream flank genes"


def test_refseq_gene_lists_count_each_gene_once():
    """Several mRNAs of one gene (same locus_tag) are listed once (Neurospora, Botrytis RefSeq GFF)."""
    from balsel import tables

    ann = {
        "chr1": [
            {"id": "NCU1", "start": 100, "end": 900},
            {"id": "NCU1", "start": 150, "end": 900},
            {"id": "NCU2", "start": 950, "end": 1200},
            {"id": "NCU2", "start": 960, "end": 1100},
        ]
    }
    genes, cds = tables.reference_genes_overlapping(ann, "chr1", 500, 1000, {"NCU1": "XP_1", "NCU2": "XP_2"})
    assert genes == ["NCU1", "NCU2"] and cds == ["XP_1", "XP_2"]
    assert tables.unique_ids(ann["chr1"]) == ["NCU1", "NCU2"]
