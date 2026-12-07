"""tables.py and sequences.py compared with the thesis code on the synthetic case of test_positions."""
import json
import os
import random

import pytest

from balsel import positions, sequences, tables
from balsel.config import default_config
from test_positions import synthetic_case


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
    assert (tmp_path / "old.csv").read_text() == (tmp_path / "new.csv").read_text()
    assert (tmp_path / "old.txt").read_text() == (tmp_path / "new.txt").read_text()

    candidate_data = [{"seq_ID": "chr1", "source": "AUGUSTUS", "type": "transcript", "start": g["start"],
                       "end": g["end"], "score": ".", "strand": "+", "phase": ".", "id": g["id"],
                       "depth": rng.uniform(2.3, 8.7), "included_bases": 150}
                      for g in ann["chr1"] if rng.random() < 0.5]
    cds = {g["id"]: f"XP_{i}" for i, g in enumerate(refseq["chr1"]) if i % 3}
    lengths = {"chr1": 123456}
    assert tables.final_candidates(summary, candidate_data, 11, refseq, cds, lengths) == \
        old.find_final_candidates(summary, candidate_data, 11, refseq, cds, lengths)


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
        sequences.extract_group(loci["ref_up_down_loci"], item["region_name"], "ref_allele", str(asm_dir),
                                str(out_new), 5000, 3, ["GCF_1.1"])
        sequences.extract_group(loci["diver_up_down_loci"], item["region_name"], "diver_allele", str(asm_dir),
                                str(out_new), 5000, 3, ["GCF_1.1"])
    assert random.getstate() == state_old

    def tree(root):
        return {os.path.relpath(os.path.join(d, f), root): open(os.path.join(d, f)).read()
                for d, _, files in os.walk(root) for f in files}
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
    assert sequences.sequence_label("GCA_1.1_GCA_1.1_ASM1v1_NW_123.1", "/x/GCA_1.1_GCA_1.1_ASM1v1_genomic.fna") \
        == "NW_123.1"
    assert sequences.sequence_label("NC_007194.1", "/x/GCF_000002655.1_genomic.fna") == "NC_007194.1"
