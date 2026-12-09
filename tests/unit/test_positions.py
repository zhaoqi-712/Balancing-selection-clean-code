"""positions.py: flank windows (B1), alignments (B2) and the whole flank analysis, compared with the
thesis code on synthetic BAM files."""
import os
import random

import pysam
import pytest

from balsel import positions
from balsel.config import default_config
from balsel_helpers import make_annotation, random_annotation


def ids(features):
    return [f["id"] for f in features]


# --- B1 -----------------------------------------------------------------------------------------------

def test_upstream_window_excludes_candidate_gene():
    ann = make_annotation()
    g = ann["chr1"]
    w = positions.flank_window("chr1", g[9]["start"], g[10]["end"], ann, 5, 5, "transcript")
    assert ids(w["upstream_position"]) == ["g5.t1", "g6.t1", "g7.t1", "g8.t1", "g9.t1"]
    assert ids(w["downstream_position"]) == ["g12.t1", "g13.t1", "g14.t1", "g15.t1", "g16.t1"]


def test_fewer_upstream_genes():
    ann = make_annotation()
    g3 = ann["chr1"][2]
    w = positions.flank_window("chr1", g3["start"], g3["end"], ann, 5, 5, "transcript")
    assert ids(w["upstream_position"]) == ["g1.t1", "g2.t1"]


def window_by_genes(ann, i, j, up=5, down=5):
    g = ann["chr1"]
    return positions.flank_window("chr1", g[i]["start"], g[j]["end"], ann, up, down, "mRNA", g[i]["id"], g[j]["id"])


def test_b24_region_at_first_gene_has_empty_upstream():
    ann = make_annotation()
    w = window_by_genes(ann, 0, 1)
    assert w["upstream_position"] == []
    assert ids(w["downstream_position"]) == ["g3.t1", "g4.t1", "g5.t1", "g6.t1", "g7.t1"]


def test_b24_region_at_last_gene_has_empty_downstream():
    # P2-N1: the coordinate method returned the candidate gene itself as downstream flank
    ann = make_annotation()
    w = window_by_genes(ann, 18, 19)
    assert w["downstream_position"] == []
    assert ids(w["upstream_position"]) == ["g14.t1", "g15.t1", "g16.t1", "g17.t1", "g18.t1"]


def test_b24_overlapping_genes():
    # g3 is long and ends after g4 and g5: ends are not sorted. The gene-ID window still takes the
    # genes before g4 and after g5.
    ann = make_annotation()
    ann["chr1"][2]["end"] = ann["chr1"][5]["end"] + 100
    w = window_by_genes(ann, 3, 4)
    assert ids(w["upstream_position"]) == ["g1.t1", "g2.t1", "g3.t1"]
    assert ids(w["downstream_position"])[0] == "g6.t1"


@pytest.mark.parametrize("seed", range(10))
def test_gene_window_equals_coordinate_window_inside_sequence(seed):
    # without overlaps and away from the sequence ends, the two methods agree
    rng = random.Random(seed)
    ann = make_annotation(40)
    for _ in range(20):
        i = rng.randrange(1, 35)
        j = i + rng.randint(0, 3)
        g = ann["chr1"]
        assert window_by_genes(ann, i, j) == positions.flank_window("chr1", g[i]["start"], g[j]["end"], ann, 5, 5,
                                                                    "mRNA")


@pytest.mark.parametrize("seed", range(10))
def test_flank_window_matches_legacy(legacy, seed):
    old = legacy("analyze_position")
    rng = random.Random(seed)
    ann = random_annotation(rng, seqs=("chr1",), n=30)
    genes = ann["chr1"]
    for _ in range(30):
        i = rng.randrange(len(genes))
        j = min(len(genes) - 1, i + rng.randint(0, 3))
        start, end = genes[i]["start"], genes[j]["end"]
        assert positions.flank_window("chr1", start, end, ann, 5, 5, "mRNA") == \
            old.find_position_seq("chr1", start, end, ann, 5, 5, "mRNA")


# --- synthetic alignments ---------------------------------------------------------------------------------

REF_LEN = 80000


def random_cigar(rng, ref_span):
    """CIGAR with soft/hard clips, matches, insertions and deletions covering ``ref_span`` bases."""
    ops = []
    clip = rng.choice([None, 4, 5])
    if clip is not None:
        ops.append((clip, rng.randint(1, 50)))
    left = ref_span
    while left > 0:
        m = min(left, rng.randint(50, 3000))
        ops.append((0, m))
        left -= m
        if left > 0:
            r = rng.random()
            if r < 0.3:
                ops.append((1, rng.randint(1, 40)))
            elif r < 0.6:
                d = min(left, rng.randint(1, 40))
                ops.append((2, d))
                left -= d
    if rng.random() < 0.5:
        ops.append((rng.choice([4, 5]), rng.randint(1, 50)))
    return ops


def write_bam(path, rng, accessions, contigs_per_assembly=3):
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": REF_LEN}]}
    reads = []
    for acc in accessions:
        for k in range(contigs_per_assembly):
            start = rng.randint(0, REF_LEN // 2)
            span = rng.randint(2000, REF_LEN - start - 1)
            cigar = random_cigar(rng, span)
            qlen = sum(n for op, n in cigar if op in (0, 1, 4))
            read = pysam.AlignedSegment()
            read.query_name = f"{acc}_{acc}_ASM1v1_CTG{k}_{rng.randint(1, 9)}.1"
            read.query_sequence = "A" * qlen
            read.flag = 16 if rng.random() < 0.5 else 0
            read.reference_id = 0
            read.reference_start = start
            read.mapping_quality = 60
            read.cigartuples = cigar
            reads.append(read)
    reads.sort(key=lambda r: r.reference_start)
    with pysam.AlignmentFile(str(path), "wb", header=header) as bam:
        for r in reads:
            bam.write(r)
    pysam.index(str(path))
    return str(path)


@pytest.mark.parametrize("seed", range(4))
def test_alignments_match_legacy(tmp_path, legacy, seed):
    old = legacy("analyze_position")
    rng = random.Random(seed)
    accs = [f"GCA_{i:09d}.1" for i in range(1, 9)]
    bam = write_bam(tmp_path / "a.bam", rng, accs)
    for _ in range(40):
        s = rng.randint(1, REF_LEN - 3000)
        e = s + rng.randint(100, 2500)
        assert positions.alignments_at(bam, "chr1", s, e) == old.extract_align_seq(bam, "chr1", s, e)


def blocks(rng, span):
    """M/I/D blocks covering ``span`` reference bases; returns (cigar, query length)."""
    ops, left = [], span
    while left > 0:
        m = min(left, rng.randint(200, 4000))
        ops.append((0, m))
        left -= m
        if left > 0:
            r = rng.random()
            if r < 0.3:
                ops.append((1, rng.randint(1, 30)))
            elif r < 0.6:
                d = min(left, rng.randint(1, 30))
                ops.append((2, d))
                left -= d
    return ops, sum(n for op, n in ops if op in (0, 1))


def write_allele_bam(path, rng, accessions, ann, regions, ref_len):
    """Every assembly is one contig along the reference. For a "divergent" assembly the contig is
    broken around a region (two alignments of the same contig with an inserted idiomorph); some
    assemblies also have an extra contig break elsewhere."""
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": ref_len}]}
    reads = []
    for acc in accessions:
        breaks = sorted((r["start"] - rng.randint(50, 500), r["end"] + rng.randint(50, 500))
                        for r in regions if rng.random() < 0.45)
        if rng.random() < 0.3:          # an extra break that splits the assembly into two contigs
            x = rng.randint(1000, ref_len - 1000)
            breaks.append((x, x + 1))
            breaks.sort()
        segments, cur = [], 0
        for b0, b1 in breaks:
            if b0 > cur:
                segments.append((cur, b0))
            cur = max(cur, b1)
        segments.append((cur, ref_len - 1))
        contig, qpos = 0, 0
        reverse = rng.random() < 0.5
        pieces = []
        for k, (s0, s1) in enumerate(segments):
            cig, qlen = blocks(rng, s1 - s0)
            pieces.append((s0, cig, qlen, contig))
            qpos += qlen + rng.randint(0, 3000)     # idiomorph / unaligned sequence
            if rng.random() < 0.15:
                contig += 1
        total = qpos + 100
        offset = 0
        for s0, cig, qlen, ctg in pieces:
            left = offset
            right = max(0, total - left - qlen)
            cigar = ([(4, left)] if left else []) + cig + ([(4, right)] if right else [])
            read = pysam.AlignedSegment()
            read.query_name = f"{acc}_{acc}_ASM1v1_CTG{ctg}.1"
            read.query_sequence = "A" * (left + qlen + right)
            read.flag = 16 if reverse else 0
            read.reference_id = 0
            read.reference_start = s0
            read.mapping_quality = 60
            read.cigartuples = cigar
            reads.append(read)
            offset += qlen + rng.randint(0, 3000)
    reads.sort(key=lambda r: r.reference_start)
    with pysam.AlignmentFile(str(path), "wb", header=header) as bam:
        for r in reads:
            bam.write(r)
    pysam.index(str(path))
    return str(path)


def synthetic_case(tmp_path, seed):
    rng = random.Random(seed)
    accs = [f"GCA_{i:09d}.1" for i in range(1, 12)]
    ann = {"chr1": []}
    pos = 500
    for i in range(60):
        length = rng.randint(300, 1500)
        ann["chr1"].append({"seq_ID": "chr1", "start": pos, "end": pos + length, "id": f"g{i + 1}.t1",
                            "rank": i + 1})
        pos += length + rng.randint(100, 800)
    ref_len = pos + 2000
    gene_data = [{"id": g["id"], "depth": rng.uniform(1, 11), "seq_ID": "chr1"} for g in ann["chr1"]]
    cand = {"chr1": []}
    for i in sorted(rng.sample(range(6, 52), 6)):
        g, h = ann["chr1"][i], ann["chr1"][i + rng.randint(0, 2)]
        cand["chr1"].append({"seq_ID": "chr1", "region_name": f"{g['id']}-{h['id']}", "start": g["start"],
                             "end": h["end"]})
    bam = write_allele_bam(tmp_path / "a.bam", rng, accs, ann, cand["chr1"], ref_len)
    return accs, ann, gene_data, cand, bam


@pytest.mark.parametrize("seed", range(8))
def test_candidate_analysis_matches_legacy(tmp_path, legacy, seed):
    old = legacy("analyze_position")
    accs, ann, gene_data, cand, bam = synthetic_case(tmp_path, seed)
    assembly_list = tmp_path / "acc.txt"
    assembly_list.write_text("\n".join(accs) + "\n")
    expected = old.analyze_all_candidate_position(cand, ann, gene_data, bam, str(assembly_list), 5, 5, 11 * 0.2,
                                                  11 * 0.3, "mRNA")
    got = positions.analyze_candidates(cand, ann, gene_data, bam, accs, default_config(), 11)
    assert got == expected


def test_synthetic_cases_keep_regions(tmp_path):
    """Guard: the synthetic data must exercise the full analysis (regions kept, both groups filled)."""
    kept = 0
    for seed in range(8):
        d = tmp_path / str(seed)
        d.mkdir()
        accs, ann, gene_data, cand, bam = synthetic_case(d, seed)
        kept += len(positions.analyze_candidates(cand, ann, gene_data, bam, accs, default_config(), 11))
    assert kept >= 8


@pytest.mark.parametrize("seed", range(4))
def test_gene_id_windows_keep_legacy_result_inside_sequence(tmp_path, legacy, seed):
    """With gene IDs (as the pipeline passes them) the result is unchanged for interior regions."""
    old = legacy("analyze_position")
    accs, ann, gene_data, cand, bam = synthetic_case(tmp_path, seed)
    assembly_list = tmp_path / "acc.txt"
    assembly_list.write_text("\n".join(accs) + "\n")
    expected = old.analyze_all_candidate_position(cand, ann, gene_data, bam, str(assembly_list), 5, 5, 11 * 0.2,
                                                  11 * 0.3, "mRNA")
    for c in cand["chr1"]:
        c["start_gene"], c["end_gene"] = c["region_name"].split("-")
    dropped = []
    got = positions.analyze_candidates(cand, ann, gene_data, bam, accs, default_config(), 11, dropped)
    assert got == expected
    assert len(got) + len(dropped) == len(cand["chr1"])


def test_region_at_sequence_start_is_recorded(tmp_path):
    accs, ann, gene_data, cand, bam = synthetic_case(tmp_path, 0)
    g = ann["chr1"]
    cand = {"chr1": [{"seq_ID": "chr1", "region_name": "g1.t1-g2.t1", "start": g[0]["start"], "end": g[1]["end"],
                      "start_gene": "g1.t1", "end_gene": "g2.t1"}]}
    dropped = []
    assert positions.analyze_candidates(cand, ann, gene_data, bam, accs, default_config(), 11, dropped) == []
    assert dropped[0]["reason"] == "at sequence end" and dropped[0]["detail"] == "no upstream flank genes"


def test_flank_depth_mean_uses_actual_flank_count():
    """P3-Q3: the mean flank depth is taken over the flank genes that exist (fewer near a sequence end)."""
    depth = {f"g{i}": {"depth": d} for i, d in enumerate([3, 3, 3, 1, 1, 1, 1, 1])}
    pos = lambda *ids: [{"id": f"g{i}"} for i in ids]
    # 3 upstream genes of depth 3: mean 3.0 >= 2.2 (the thesis code computed 9 / 5 = 1.8)
    assert positions.flank_depth_ok({"upstream_position": pos(0, 1, 2), "downstream_position": pos(3, 4, 5, 6, 7)},
                                    depth, 2.2)
    assert not positions.flank_depth_ok({"upstream_position": pos(3, 4), "downstream_position": pos(5, 6, 7)},
                                        depth, 2.2)
    # an empty side never passes, and does not raise
    assert not positions.flank_depth_ok({"upstream_position": [], "downstream_position": pos(3)}, depth, 1.5)
    assert positions.flank_depth_ok({"upstream_position": [], "downstream_position": pos(0)}, depth, 2.2)
