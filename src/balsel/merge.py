"""Candidate genes (intermediate depth) and their merging into candidate regions.

Ported from legacy ``merge_region.py``.
"""

from __future__ import annotations

from .gff import GFF_COLUMNS
from .log import get_logger

log = get_logger("merge")

# output of depth.average_depth: the GFF columns (the AUGUSTUS attribute column is the gene ID), the mean
# depth and the number of positions with a depth value
DEPTH_COLUMNS = [*GFF_COLUMNS[:8], "id", "depth", "included_bases"]


def read_depth_table(path: str) -> list[dict]:
    """Read the output of ``depth.average_depth``, one feature per line.

    Args:
        path: the table.

    Returns:
        One dict per feature with the keys of ``DEPTH_COLUMNS``; start, end, depth and included_bases are numbers.
    """
    rows = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            row = dict(zip(DEPTH_COLUMNS, line.split("\t"), strict=False))
            row["start"] = int(row["start"])
            row["end"] = int(row["end"])
            row["depth"] = float(row["depth"])
            row["included_bases"] = int(row["included_bases"])
            rows.append(row)
    return rows


def filter_candidates(
    gene_data: list[dict], lower: float, upper: float, min_length: int = 1, min_overlap: int = 1
) -> list[dict]:
    """Candidate genes: long enough, enough positions in intermediate-depth regions, and a mean depth in the window.

    The depth comparison is strict (lower < depth < upper), as in the thesis code.

    Args:
        gene_data: rows of ``read_depth_table`` (depth over the intermediate-depth regions).
        lower: lower end of the depth window (number of assemblies).
        upper: upper end of the depth window.
        min_length: genes must be longer than this (end - start, bp).
        min_overlap: minimum number of the gene's positions in intermediate-depth regions.
    """
    out = []
    for row in gene_data:
        if row["end"] - row["start"] <= min_length:
            continue
        if row["included_bases"] < min_overlap:
            continue
        if lower < row["depth"] < upper:
            out.append(row)
    return out


def by_id(gene_data: list[dict]) -> dict:
    """Index rows by their "id": {id: row}.

    Args:
        gene_data: rows with an "id" key, e.g. from ``read_depth_table``.
    """
    return {row["id"]: row for row in gene_data}


def group_by_sequence(candidate_data: list[dict]) -> dict:
    """Group candidate genes by sequence, keeping seq_ID, start, end, depth and id.

    Args:
        candidate_data: candidate gene rows (``filter_candidates``).

    Returns:
        {seq_ID: [gene, ...]} in input order.
    """
    grouped: dict[str, list[dict]] = {}
    for row in candidate_data:
        grouped.setdefault(row["seq_ID"], []).append(
            {
                "seq_ID": row["seq_ID"],
                "start": row["start"],
                "end": row["end"],
                "depth": row["depth"],
                "id": row["id"],
            }
        )
    return grouped


def merge_candidates(candidates_by_seq: dict, annotation_by_id: dict, rank_distance: int = 2) -> dict:
    """Merge consecutive candidate genes whose annotation rank differs by at most ``rank_distance`` into regions.

    A region is named "<first gene>-<last gene>" (or after its only gene). The next gene is compared with the
    rank of the last gene added to the region, which the region keeps as "rank".

    Args:
        candidates_by_seq: candidate genes per sequence (``group_by_sequence``), in position order.
        annotation_by_id: {seq_ID: {gene ID: feature}} of the AUGUSTUS annotation (with "rank").
        rank_distance: largest rank difference that is merged (``candidates.merge_rank_distance``).

    Returns:
        {seq_ID: [region, ...]}.
    """
    merged_all: dict[str, list[dict]] = {}
    for seq, candidates in candidates_by_seq.items():
        annotation_seq = annotation_by_id[seq]
        merged_all[seq] = []
        merged: dict = {}
        n = len(candidates)
        for i in range(n):
            gene_i = candidates[i]["id"]
            ann_i = annotation_seq[gene_i]
            if not merged:
                merged = {
                    "seq_ID": seq,
                    "region_name": gene_i,
                    "start_gene": gene_i,
                    "end_gene": gene_i,
                    "start": ann_i["start"],
                    "end": ann_i["end"],
                    "rank": ann_i["rank"],
                    "gene_included": [gene_i],
                    "gene_number": 1,
                }
            if n == 1 or i == n - 1:
                merged_all[seq].append(merged)
                break
            gene_next = candidates[i + 1]["id"]
            ann_next = annotation_seq[gene_next]
            if abs(ann_next["rank"] - merged["rank"]) <= rank_distance:
                included = merged["gene_included"] + [gene_next]
                merged = {
                    "seq_ID": seq,
                    "region_name": f"{merged['start_gene']}-{gene_next}",
                    "start_gene": merged["start_gene"],
                    "end_gene": gene_next,
                    "start": merged["start"],
                    "end": ann_next["end"],
                    "rank": ann_next["rank"],
                    "gene_included": included,
                    "gene_number": len(included),
                }
            else:
                merged_all[seq].append(merged)
                merged = {}
    return merged_all


def candidate_regions(
    region_depth_file: str,
    lower: float,
    upper: float,
    annotation_by_id: dict,
    min_gene_length: int,
    min_overlap: int,
    rank_distance: int = 2,
):
    """Candidate genes and the candidate regions they form.

    Args:
        region_depth_file: mean depth per gene over the intermediate-depth regions.
        lower: lower end of the depth window (number of assemblies).
        upper: upper end of the depth window.
        annotation_by_id: {seq_ID: {gene ID: feature}} of the AUGUSTUS annotation.
        min_gene_length: ``candidates.min_gene_length``.
        min_overlap: ``candidates.min_overlap``.
        rank_distance: ``candidates.merge_rank_distance``.

    Returns:
        (candidate gene rows, {seq_ID: [merged region, ...]}).
    """
    gene_data = read_depth_table(region_depth_file)
    candidate_data = filter_candidates(gene_data, lower, upper, min_gene_length, min_overlap)
    merged = merge_candidates(group_by_sequence(candidate_data), annotation_by_id, rank_distance)
    n_regions = sum(len(v) for v in merged.values())
    log.info("%d candidate genes merged into %d candidate regions", len(candidate_data), n_regions)
    return candidate_data, merged
