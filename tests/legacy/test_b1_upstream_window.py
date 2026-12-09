"""B1: find_position_seq() must return the 5 genes strictly upstream of a candidate region.

The original code (commit f7ffb5a) returned genes [k-4 .. k] for a region whose first gene is k,
so the candidate gene itself was used as the nearest upstream flank. See docs/phase2_test_run/bug_log.md.
"""
from analyze_position import find_position_seq


def make_annotation(n_genes=20, seq="chr1"):
    """n_genes non-overlapping transcripts g1..gN, sorted by start, 1000 bp apart."""
    genes = []
    for i in range(n_genes):
        genes.append({
            "seq_ID": seq,
            "start": 1000 * (i + 1),
            "end": 1000 * (i + 1) + 500,
            "id": f"g{i + 1}.t1",
            "rank": i + 1,
        })
    return {seq: genes}


def ids(genes):
    return [g["id"] for g in genes]


def test_upstream_window_excludes_candidate_gene():
    ann = make_annotation()
    genes = ann["chr1"]
    g10, g11 = genes[9], genes[10]  # candidate region g10-g11
    result = find_position_seq("chr1", g10["start"], g11["end"], ann, 5, 5, "transcript")
    assert ids(result["upstream_position"]) == ["g5.t1", "g6.t1", "g7.t1", "g8.t1", "g9.t1"]
    assert ids(result["downstream_position"]) == ["g12.t1", "g13.t1", "g14.t1", "g15.t1", "g16.t1"]


def test_single_gene_region():
    ann = make_annotation()
    g10 = ann["chr1"][9]
    result = find_position_seq("chr1", g10["start"], g10["end"], ann, 5, 5, "transcript")
    assert ids(result["upstream_position"]) == ["g5.t1", "g6.t1", "g7.t1", "g8.t1", "g9.t1"]
    assert ids(result["downstream_position"]) == ["g11.t1", "g12.t1", "g13.t1", "g14.t1", "g15.t1"]


def test_fewer_than_five_upstream_genes():
    ann = make_annotation()
    g3 = ann["chr1"][2]
    result = find_position_seq("chr1", g3["start"], g3["end"], ann, 5, 5, "transcript")
    assert ids(result["upstream_position"]) == ["g1.t1", "g2.t1"]


def test_region_at_first_gene_is_skipped():
    # A region at the first gene of a sequence has no upstream genes. find_position_seq() returns
    # None (the region is skipped), both before and after the B1 fix, because down_position stays 0
    # for the first gene (issue B24). This test pins that behaviour.
    ann = make_annotation()
    g1 = ann["chr1"][0]
    assert find_position_seq("chr1", g1["start"], g1["end"], ann, 5, 5, "transcript") is None
