"""Flank genes, allele groups and per-assembly flank positions for each candidate region.

Ported from legacy ``analyze_position.py`` (with the phase 2 fixes B1 and B2).

For every candidate region:
1. take the ``up_num`` genes upstream and ``down_num`` genes downstream (AUGUSTUS annotation);
2. require a mean flank depth >= the lower depth limit on at least one side;
3. assemblies with an alignment that fully covers the region form the "ref_allele" group, all other
   assemblies the "diver_allele" group;
4. for each assembly, find the outermost upstream and downstream flank genes that it aligns to, on
   one shared contig, and compare the distance between them with the reference;
5. keep regions with enough assemblies in both groups.
"""
from __future__ import annotations

import json
import os

import pysam

from .log import get_logger
from .merge import by_id

log = get_logger("positions")


def save_json(obj, path: str) -> str:
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, indent=4, ensure_ascii=False)
    return path


def load_json(path: str):
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


# --- alignments at one reference interval ---------------------------------------------------------

def read_coordinate(read, position: int) -> int:
    """Coordinate on the (assembly) query sequence that aligns to reference ``position``."""
    read_self_start = read.query_alignment_start
    read_reference_start = read.reference_start
    cigar = read.cigartuples

    insertion = deletion = length_reference = hard_mask = 0
    length_ref_0 = position - read_reference_start + 1

    hard_total = sum(length for op, length in cigar if op == 5)
    read_length = read.query_length + hard_total

    for op, length in cigar:
        if op == 5:            # hard clip
            hard_mask = length
        elif op == 4:          # soft clip
            continue
        elif op == 1:          # insertion
            insertion += length
        elif op == 2:          # deletion
            deletion += length
            length_reference += length
        elif op in (0, 6, 7, 8, 9):
            length_reference += length
        if length_reference > length_ref_0:
            if op == 2:
                deletion = deletion - (length_reference - length_ref_0)
            break

    coordinate = hard_mask + read_self_start + length_ref_0 + insertion - deletion
    if read.is_reverse:
        coordinate = read_length - coordinate + 1
    return coordinate


def alignments_at(bam_path: str, seq: str, start: int, end: int, full_cover: bool = True,
                  min_length_fraction: float = 0.9) -> dict:
    """Assembly alignments over reference ``seq:start-end``.

    Only alignments that cover the whole interval (``full_cover``) and whose aligned length on the
    assembly is at least ``min_length_fraction`` of the interval are kept. Read names are
    "<accession>_<...>_<contig>"; the full name is kept as the contig ID (B2)."""
    info = {"pos_info": {"seq": seq, "start": start, "end": end}, "seq_info": []}
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for read in bam.fetch(seq, start, end):
            if full_cover and (read.reference_start > start or read.reference_end < end):
                continue
            name_all = read.query_name
            name_parse = name_all.split("_")
            accession = name_parse[0] + "_" + name_parse[1]
            if not read.is_reverse:
                orientation = "forward"
                c_start = read_coordinate(read, start)
                c_end = read_coordinate(read, end)
            else:
                orientation = "reverse"
                c_start = read_coordinate(read, end)
                c_end = read_coordinate(read, start)
            read_length = abs(c_end - c_start + 1)
            ref_length = abs(end - start + 1)
            if read_length < min_length_fraction * ref_length:
                continue
            info["seq_info"].append({
                "Genome_accession": accession,
                "seq_ID": name_all,
                "start": c_start,
                "end": c_end,
                "orientation": orientation,
            })
    return info


def aligned_assemblies(align_info: dict) -> list[str]:
    """Accessions with an alignment (in alignment order, may repeat)."""
    return [s["Genome_accession"] for s in align_info["seq_info"]]


def not_aligned_assemblies(aligned: list[str], all_assemblies: list[str]) -> list[str]:
    # set difference as in the thesis code; the order depends on PYTHONHASHSEED (fixed to 0 by the CLI)
    return list(set(all_assemblies) - set(aligned))


# --- flank windows ------------------------------------------------------------------------------------

def flank_window(sequence_id: str, start: int, end: int, annotation_sorted: dict, up_num: int, down_num: int,
                 feature_type: str):
    """The ``up_num`` features before and ``down_num`` features after a region, or None when the region
    is not found (see the note on chromosome ends below)."""
    features = annotation_sorted[sequence_id]
    n = len(features)
    up_position = 0
    down_position = 0
    for i in range(1, n):
        # B1 fix (phase 2): strict "<" on the left, so a region starting at gene k gets genes
        # k-up_num .. k-1 as upstream flank (the thesis code included gene k itself).
        if features[i - 1]["start"] < start <= features[i]["start"]:
            up_position = i
        if features[i - 1]["end"] <= end <= features[i]["end"]:
            down_position = i - 1
        if i == n - 1:
            break

    if not (up_position > 0 and down_position > 0):
        log.warning("Warning! sequence %s,start %s, end %s is not found in %s of reference genome.",
                    sequence_id, start, end, sequence_id)
        return None

    n_up = up_position
    n_down = n - down_position - 1
    upstream, downstream = [], []
    if n_up >= up_num:
        upstream = features[up_position - up_num:up_position]
    elif up_num > n_up >= 1:
        upstream = features[0:up_position]
    if n_down >= down_num:
        downstream = features[down_position + 1:down_position + down_num + 1]
    elif down_num > n_down >= 1:
        downstream = features[down_position + 1:n]
    return {
        "position": {"seq_ID": sequence_id, "start": start, "end": end},
        "type": feature_type,
        "upstream_position": list(upstream),
        "downstream_position": list(downstream),
    }


def flank_depth_ok(window: dict, gene_depth_by_id: dict, up_num: int, down_num: int, cutoff: float) -> bool:
    """Mean depth of the upstream or of the downstream flank genes >= ``cutoff``. The sum is divided by
    ``up_num``/``down_num`` even when fewer flank genes exist (thesis behaviour)."""
    up = sum(float(gene_depth_by_id[p["id"]]["depth"]) for p in window["upstream_position"])
    down = sum(float(gene_depth_by_id[p["id"]]["depth"]) for p in window["downstream_position"])
    return up / up_num >= cutoff or down / down_num >= cutoff


# --- allele groups and flank positions ------------------------------------------------------------------

def region_alignments(window: dict, bam_path: str, all_assemblies: list[str], min_length_fraction: float) -> dict:
    def at(pos):
        return alignments_at(bam_path, pos["seq_ID"], pos["start"], pos["end"],
                             min_length_fraction=min_length_fraction)

    region = window["position"]
    region_info = alignments_at(bam_path, region["seq_ID"], region["start"], region["end"],
                                min_length_fraction=min_length_fraction)
    involved = aligned_assemblies(region_info)
    return {
        "position_assembly": {
            "involved_assembly": involved,
            "uninvolved_assembly": not_aligned_assemblies(involved, all_assemblies),
        },
        "upstream_position_assembly": [at(p) for p in window["upstream_position"]],
        "downstream_position_assembly": [at(p) for p in window["downstream_position"]],
    }


def _presence(assembly: str, alignments: list[dict]) -> list[bool]:
    return [assembly in [s["Genome_accession"] for s in a["seq_info"]] for a in alignments]


def group_status(alignment: dict) -> dict:
    """For each assembly of each group: is it aligned at each upstream / downstream flank gene?"""
    up = alignment["upstream_position_assembly"]
    down = alignment["downstream_position_assembly"]

    def status(assemblies):
        return {a: {"upstream_status": _presence(a, up), "downstream_status": _presence(a, down)}
                for a in assemblies}

    return {
        "ref_allele": status(alignment["position_assembly"]["involved_assembly"]),
        "diver_allele": status(alignment["position_assembly"]["uninvolved_assembly"]),
    }


_LOCI_KEYS = ["upstream_rank", "upstream_ref_position", "upstream_read_sequence_ID", "upstream_read_position",
              "downstream_rank", "downstream_ref_position", "downstream_read_sequence_ID",
              "downstream_read_position", "interval difference(%)", "seq_chromosome", "read_interval",
              "ref_interval"]


def _first_present(status: list[bool], positions: list[dict], aligns: list[dict], genome_id: str, from_end: bool):
    """Outermost flank gene the assembly aligns to: upstream counts from the far end (index 0),
    downstream from the far end (index -1)."""
    n = len(status)
    for k in range(1, n + 1):
        idx = -k if from_end else k - 1
        if status[idx]:
            seq_ids, by_seq = [], {}
            for entry in aligns[idx]["seq_info"]:
                if entry["Genome_accession"] == genome_id:
                    seq_ids.append(entry["seq_ID"])
                    by_seq[entry["seq_ID"]] = entry   # one entry per contig assumed (thesis code)
            return k, positions[idx], seq_ids, by_seq
    return None


def flank_loci(group: dict, window: dict, alignment: dict) -> dict:
    """Per assembly: outermost aligned flank genes, shared contig and interval lengths."""
    up_positions = window["upstream_position"]
    down_positions = window["downstream_position"]
    up_align = alignment["upstream_position_assembly"]
    down_align = alignment["downstream_position_assembly"]
    loci = {}
    for genome_id, status in group.items():
        sel = {key: False for key in _LOCI_KEYS}
        up = _first_present(status["upstream_status"], up_positions, up_align, genome_id, from_end=False)
        if up:
            sel["upstream_rank"], sel["upstream_ref_position"] = up[0], up[1]
            sel["upstream_read_sequence_ID"], sel["upstream_read_position"] = up[2], up[3]
        down = _first_present(status["downstream_status"], down_positions, down_align, genome_id, from_end=True)
        if down:
            sel["downstream_rank"], sel["downstream_ref_position"] = down[0], down[1]
            sel["downstream_read_sequence_ID"], sel["downstream_read_position"] = down[2], down[3]

        up_seq = sel["upstream_read_sequence_ID"]
        down_seq = sel["downstream_read_sequence_ID"]
        if not up_seq or not down_seq:
            continue
        # set intersection as in the thesis code (order depends on PYTHONHASHSEED)
        common = list(set(up_seq).intersection(down_seq))
        if not common:
            continue
        sel["seq_chromosome"] = common
        seq = list(common)[0]   # one shared contig assumed (thesis code)

        read_up = sel["upstream_read_position"][seq]
        read_down = sel["downstream_read_position"][seq]
        read_interval = abs(read_down["end"] - read_up["start"])
        sel["read_interval"] = read_interval
        ref_interval = sel["downstream_ref_position"]["end"] - sel["upstream_ref_position"]["start"]
        sel["ref_interval"] = ref_interval
        sel["interval difference(%)"] = abs(ref_interval - read_interval) * 100 / ref_interval
        loci[genome_id] = sel
    return loci


def filter_loci(loci: dict, max_difference_pct: float) -> dict:
    return {g: s for g, s in loci.items()
            if s["interval difference(%)"] is not False and s["interval difference(%)"] < max_difference_pct}


def analyze_candidates(candidate_merge: dict, annotation_sorted: dict, gene_depth_data: list[dict], bam_path: str,
                       all_assemblies: list[str], cfg: dict, genome_num: int) -> list[dict]:
    """Run the flank analysis for every merged candidate region; returns the kept regions."""
    fl = cfg["flanks"]
    up_num, down_num = int(fl["upstream_genes"]), int(fl["downstream_genes"])
    lower_limit = genome_num * cfg["depth"]["lower_fraction"]
    minimal_alignment = genome_num * fl["min_alignment_fraction"]
    feature_type = cfg["annotation"]["type_ref"]   # stored as "type" (thesis code passes the RefSeq type)
    depth_by_id = by_id(gene_depth_data)

    summary, dropped = [], {}

    def drop(reason):
        dropped[reason] = dropped.get(reason, 0) + 1

    for seq_id, candidates in candidate_merge.items():
        for candidate in candidates:
            name = candidate["region_name"]
            window = flank_window(seq_id, candidate["start"], candidate["end"], annotation_sorted,
                                  up_num, down_num, feature_type)
            if window is None:
                drop("not found in annotation")
                continue
            if not flank_depth_ok(window, depth_by_id, up_num, down_num, lower_limit):
                log.info("%s dropped: flank depth below %.2f", name, lower_limit)
                drop("flank depth")
                continue
            alignment = region_alignments(window, bam_path, all_assemblies, fl["min_read_length_fraction"])
            status = group_status(alignment)
            loci = {
                "ref_up_down_loci": filter_loci(flank_loci(status["ref_allele"], window, alignment),
                                                fl["max_interval_difference_pct"]),
                "diver_up_down_loci": filter_loci(flank_loci(status["diver_allele"], window, alignment),
                                                  fl["max_interval_difference_pct"]),
            }
            n_ref = len(loci["ref_up_down_loci"])
            n_div = len(loci["diver_up_down_loci"])
            if n_ref == 0 or n_div == 0:
                log.info("%s dropped: an allele group is empty (ref %d, divergent %d)", name, n_ref, n_div)
                drop("empty allele group")
                continue
            if n_ref + n_div < minimal_alignment:
                log.info("%s dropped: %d assemblies with both flanks < %.2f", name, n_ref + n_div, minimal_alignment)
                drop("too few assemblies")
                continue
            if n_ref < minimal_alignment / 3 or n_div < minimal_alignment / 3:
                log.info("%s dropped: group size ref %d / divergent %d < %.2f", name, n_ref, n_div,
                         minimal_alignment / 3)
                drop("small allele group")
                continue
            summary.append({"region_name": name, "position_info": window, "up_down_loci": loci})

    log.info("%d candidate regions kept; dropped: %s", len(summary), dropped or "none")
    return summary
