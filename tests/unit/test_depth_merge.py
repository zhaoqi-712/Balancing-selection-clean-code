"""depth.py and merge.py: same results as the thesis code on random inputs."""
import random

import pytest

from balsel import depth, gff, merge
from balsel_helpers import random_annotation


def write_depth(path, rng, seqs=("chr1", "chr2"), length=3000, n=11):
    with open(path, "w") as fh:
        for seq in seqs:
            d = rng.randint(0, n)
            for pos in range(1, length + 1):
                if rng.random() < 0.02:
                    d = rng.randint(0, n)
                fh.write(f"{seq}\t{pos}\t{d}\n")


@pytest.mark.parametrize("seed", [1, 2, 3])
def test_depth_filters_match_legacy(tmp_path, legacy, seed):
    old = legacy("depth_calculation")
    rng = random.Random(seed)
    base = tmp_path / "base.txt"
    write_depth(base, rng)
    old.filter_depth_to_bed(str(base), str(tmp_path / "old_f.bed"), 2.2, 8.8)
    depth.filter_depth_to_bed(str(base), str(tmp_path / "new_f.bed"), 2.2, 8.8)
    assert (tmp_path / "old_f.bed").read_text() == (tmp_path / "new_f.bed").read_text()

    # length filter and position filter on a fixed merged file
    merged = tmp_path / "merged.bed"
    merged.write_text("chr1\t0\t150\nchr1\t160\t600\nchr2\t10\t211\nchr2\t300\t302\n")
    old.filter_region_length(str(merged), str(tmp_path / "old_len.bed"), 200)
    depth.filter_region_length(str(merged), str(tmp_path / "new_len.bed"), 200)
    assert (tmp_path / "old_len.bed").read_text() == (tmp_path / "new_len.bed").read_text()
    old.filter_region_nucleotides(str(base), str(merged), str(tmp_path / "old_pos.txt"))
    depth.filter_positions_in_regions(str(base), str(merged), str(tmp_path / "new_pos.txt"))
    assert (tmp_path / "old_pos.txt").read_text() == (tmp_path / "new_pos.txt").read_text()


def test_average_depth_matches_legacy(tmp_path, legacy):
    old = legacy("depth_calculation")
    rng = random.Random(7)
    base = tmp_path / "base.txt"
    write_depth(base, rng)
    gff_path = tmp_path / "a.gff"
    with open(gff_path, "w") as fh:
        fh.write("# comment\n")
        for i in range(30):
            s = rng.randint(1, 2900)
            seq = rng.choice(["chr1", "chr2", "chr3"])
            fh.write(f"{seq}\tAUGUSTUS\ttranscript\t{s}\t{s + rng.randint(0, 400)}\t0.5\t+\t.\tg{i}.t1\n")
    old.calculate_average_depth(str(base), str(gff_path), str(tmp_path / "old.txt"))
    depth.average_depth(str(base), str(gff_path), str(tmp_path / "new.txt"))
    assert (tmp_path / "old.txt").read_text() == (tmp_path / "new.txt").read_text()


def write_depth_table(path, ann, rng, n=11):
    with open(path, "w") as fh:
        for seq, genes in ann.items():
            for g in genes:
                fh.write("\t".join([seq, "AUGUSTUS", "transcript", str(g["start"]), str(g["end"]), "0.9", "+", ".",
                                    g["id"], str(rng.choice([0, rng.uniform(0, n)])),
                                    str(rng.choice([0, 50, 150, 400]))]) + "\n")


@pytest.mark.parametrize("seed", range(5))
def test_candidate_merging_matches_legacy(tmp_path, legacy, seed):
    old = legacy("merge_region")
    rng = random.Random(seed)
    ann = random_annotation(rng)
    by_id = gff.annotation_by_id(ann)
    table = tmp_path / "region_depth.txt"
    write_depth_table(table, ann, rng)
    old_data, old_merge = old.process_merging(str(table), "gene_id", 2.2, 8.8, by_id, 300, 100)
    new_data, new_merge = merge.candidate_regions(str(table), 2.2, 8.8, by_id, 300, 100, 2)
    assert new_data == old_data
    assert new_merge == old_merge


@pytest.mark.parametrize("seed", [11, 12, 13])
def test_fast_depth_functions_match_legacy_on_sparse_positions(tmp_path, legacy, seed):
    """Speed-up (phase 4): prefix sums and binary search give the same files as the thesis code, also on
    the sparse position file of intermediate-depth regions and with many regions."""
    old = legacy("depth_calculation")
    rng = random.Random(seed)
    base = tmp_path / "base.txt"
    write_depth(base, rng, seqs=("chr1", "chr2", "chr3"), length=5000)
    # non-overlapping regions as from bedtools merge (and some sequences without regions)
    merged = tmp_path / "merged.bed"
    with open(merged, "w") as fh:
        for seq in ("chr1", "chr3"):
            pos = 0
            while True:
                start = pos + rng.randint(1, 300)
                end = start + rng.randint(1, 250)
                if end > 5000:
                    break
                fh.write(f"{seq}\t{start}\t{end}\n")
                pos = end
    old.filter_region_nucleotides(str(base), str(merged), str(tmp_path / "old_pos.txt"))
    depth.filter_positions_in_regions(str(base), str(merged), str(tmp_path / "new_pos.txt"))
    assert (tmp_path / "old_pos.txt").read_text() == (tmp_path / "new_pos.txt").read_text()

    gff_path = tmp_path / "a.gff"
    with open(gff_path, "w") as fh:
        for i in range(300):
            s = rng.randint(1, 4900)
            seq = rng.choice(["chr1", "chr2", "chr3", "chr4"])
            fh.write(f"{seq}\tAUGUSTUS\ttranscript\t{s}\t{s + rng.randint(0, 600)}\t0.5\t+\t.\tg{i}.t1\n")
    for name in ("base.txt", "new_pos.txt"):
        old.calculate_average_depth(str(tmp_path / name), str(gff_path), str(tmp_path / f"old_{name}"))
        depth.average_depth(str(tmp_path / name), str(gff_path), str(tmp_path / f"new_{name}"))
        assert (tmp_path / f"old_{name}").read_text() == (tmp_path / f"new_{name}").read_text()
