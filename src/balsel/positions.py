"""Flank genes, allele groups and per-assembly flank positions for each candidate region.

Ported from legacy ``analyze_position.py`` (with the phase 2 fixes B1 and B2).

For every candidate region:
1. take the ``up_num`` genes upstream and ``down_num`` genes downstream (AUGUSTUS annotation);
2. require a mean flank depth >= the lower depth limit on at least one side;
3. assemblies with an alignment that fully covers the region form the "ref_allele" group, all other
   assemblies the "diver_allele" group (``flanks.group_by: region``, the thesis rule); with
   ``group_by: coverage`` an assembly is "ref_allele" when its alignments together cover at least
   ``flanks.group_min_coverage`` of the region, so a split alignment still counts;
4. for each assembly, find the outermost upstream and downstream flank genes that it aligns to, on
   one shared contig, and compare the distance between them with the reference;
5. keep regions with enough assemblies in both groups.
"""

from __future__ import annotations

import json
import os
from dataclasses import dataclass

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


def accession_of(contig_name: str) -> str:
    """Assembly accession of a contig in the BAM file: its first two "_"-separated fields, e.g.
    "GCA_000001.1" of "GCA_000001.1_ASM1v1_contig_7" (``download.prefix_fasta_headers`` adds that prefix).
    """
    parts = contig_name.split("_")
    return f"{parts[0]}_{parts[1]}"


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
        if op == 5:  # hard clip
            hard_mask = length
        elif op == 4:  # soft clip
            continue
        elif op == 1:  # insertion
            insertion += length
        elif op == 2:  # deletion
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


def alignments_at(
    bam_path: str, seq: str, start: int, end: int, full_cover: bool = True, min_length_fraction: float = 0.9
) -> dict:
    """Assembly alignments over reference ``seq:start-end``.

    Only alignments that cover the whole interval (``full_cover``) and whose aligned length on the
    assembly is at least ``min_length_fraction`` of the interval are kept. Read names are
    "<accession>_<...>_<contig>"; the full name is kept as the contig ID (B2).
    """
    info = {"pos_info": {"seq": seq, "start": start, "end": end}, "seq_info": []}
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for read in bam.fetch(seq, start, end):
            if full_cover and (read.reference_start > start or read.reference_end < end):
                continue
            name_all = read.query_name
            accession = accession_of(name_all)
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
            info["seq_info"].append(
                {
                    "Genome_accession": accession,
                    "seq_ID": name_all,
                    "start": c_start,
                    "end": c_end,
                    "orientation": orientation,
                }
            )
    return info


def aligned_assemblies(align_info: dict) -> list[str]:
    """Accessions with an alignment (in alignment order, may repeat)."""
    return [s["Genome_accession"] for s in align_info["seq_info"]]


def not_aligned_assemblies(aligned: list[str], all_assemblies: list[str]) -> list[str]:
    # set difference as in the thesis code; the order depends on PYTHONHASHSEED (fixed to 0 by the CLI)
    return list(set(all_assemblies) - set(aligned))


# --- flank windows ------------------------------------------------------------------------------------


def flank_window(
    sequence_id: str,
    start: int,
    end: int,
    annotation_sorted: dict,
    up_num: int,
    down_num: int,
    feature_type: str,
    start_gene: str | None = None,
    end_gene: str | None = None,
):
    """The ``up_num`` features before the region's first gene and the ``down_num`` features after its
    last gene.

    B24 fix (phase 3): the first and last genes are found by their IDs in the sorted annotation, so
    the window is right at the ends of a sequence and when genes overlap. The thesis code located them
    by comparing coordinates, which returned no window when the region started at the first gene of a
    sequence (the region was dropped with a "not found" warning) and gave a downstream window that held
    the candidate gene itself when the region ended at the last gene (P2-N1). Without gene IDs the
    region is located by coordinates as before.

    Returns None when the region's genes are not in the annotation.
    """
    features = annotation_sorted[sequence_id]
    n = len(features)
    if start_gene is not None and end_gene is not None:
        index = {f["id"]: i for i, f in enumerate(features)}
        if start_gene not in index or end_gene not in index:
            log.warning(
                "Region %s-%s on %s: genes not found in the annotation", start_gene, end_gene, sequence_id
            )
            return None
        first, last = index[start_gene], index[end_gene]
        upstream = features[max(0, first - up_num) : first]
        downstream = features[last + 1 : last + 1 + down_num]
    else:
        up_position = down_position = 0
        for i in range(1, n):
            if features[i - 1]["start"] < start <= features[i]["start"]:
                up_position = i
            if features[i - 1]["end"] <= end <= features[i]["end"]:
                down_position = i - 1
        if not (up_position > 0 and down_position > 0):
            log.warning(
                "Warning! sequence %s,start %s, end %s is not found in %s of reference genome.",
                sequence_id,
                start,
                end,
                sequence_id,
            )
            return None
        upstream = features[max(0, up_position - up_num) : up_position]
        n_down = n - down_position - 1
        downstream = features[down_position + 1 : down_position + 1 + min(down_num, n_down)]
    return {
        "position": {"seq_ID": sequence_id, "start": start, "end": end},
        "type": feature_type,
        "upstream_position": list(upstream),
        "downstream_position": list(downstream),
    }


FLANK_DEPTH_RULES = ("either", "both")


def flank_depth_ok(window: dict, gene_depth_by_id: dict, cutoff: float, rule: str = "either") -> bool:
    """Mean depth of the flank genes >= ``cutoff`` on one side (``rule`` "either", the thesis code) or on
    both sides ("both"). The mean is taken over the flank genes that exist, which is fewer than the
    configured number near a sequence end (P3-Q3; the thesis code always divided by the configured
    number). A side without flank genes never passes.
    """

    def mean_ok(positions):
        if not positions:
            return False
        total = sum(float(gene_depth_by_id[p["id"]]["depth"]) for p in positions)
        return total / len(positions) >= cutoff

    up, down = mean_ok(window["upstream_position"]), mean_ok(window["downstream_position"])
    if rule == "both":
        return up and down
    if rule == "either":
        return up or down
    raise ValueError(f"unknown flank depth rule '{rule}'; use one of {FLANK_DEPTH_RULES}")


# --- allele groups and flank positions ------------------------------------------------------------------

GROUP_RULES = ("region", "coverage")


def covered_assemblies(bam_path: str, seq: str, start: int, end: int, min_coverage: float) -> list[str]:
    """Accessions whose alignments, merged, cover at least ``min_coverage`` of reference ``seq:start-end``
    (1-based, inclusive), in order of their first alignment. Every alignment counts, also when the
    assembly's sequence is split over several alignments (contig break, indel, rearrangement).
    """
    spans: dict[str, list[tuple[int, int]]] = {}
    lo, hi = start - 1, end  # 0-based half-open
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for read in bam.fetch(seq, lo, hi):
            if read.is_unmapped or read.is_secondary:
                continue
            a, b = max(read.reference_start, lo), min(read.reference_end, hi)
            if a < b:
                spans.setdefault(accession_of(read.query_name), []).append((a, b))
    length = hi - lo
    result = []
    for accession, intervals in spans.items():
        covered, cur_a, cur_b = 0, None, None
        for a, b in sorted(intervals):
            if cur_b is None or a > cur_b:
                if cur_b is not None:
                    covered += cur_b - cur_a
                cur_a, cur_b = a, b
            else:
                cur_b = max(cur_b, b)
        covered += cur_b - cur_a
        if covered >= min_coverage * length:
            result.append(accession)
    return result


def region_alignments(
    window: dict,
    bam_path: str,
    all_assemblies: list[str],
    min_length_fraction: float,
    group_by: str = "region",
    min_coverage: float = 0.9,
) -> dict:
    region = window["position"]
    if group_by == "region":
        region_info = alignments_at(
            bam_path,
            region["seq_ID"],
            region["start"],
            region["end"],
            min_length_fraction=min_length_fraction,
        )
        involved = aligned_assemblies(region_info)
    elif group_by == "coverage":
        involved = covered_assemblies(
            bam_path, region["seq_ID"], region["start"], region["end"], min_coverage
        )
    else:
        raise ValueError(f"unknown grouping rule '{group_by}'; use one of {GROUP_RULES}")
    return flank_alignments(
        window, bam_path, involved, not_aligned_assemblies(involved, all_assemblies), min_length_fraction
    )


def _presence(assembly: str, alignments: list[dict]) -> list[bool]:
    return [assembly in [s["Genome_accession"] for s in a["seq_info"]] for a in alignments]


def group_status(alignment: dict) -> dict:
    """For each assembly of each group: is it aligned at each upstream / downstream flank gene?"""
    up = alignment["upstream_position_assembly"]
    down = alignment["downstream_position_assembly"]

    def status(assemblies):
        return {
            a: {"upstream_status": _presence(a, up), "downstream_status": _presence(a, down)}
            for a in assemblies
        }

    return {
        "ref_allele": status(alignment["position_assembly"]["involved_assembly"]),
        "diver_allele": status(alignment["position_assembly"]["uninvolved_assembly"]),
    }


_LOCI_KEYS = [
    "upstream_rank",
    "upstream_ref_position",
    "upstream_read_sequence_ID",
    "upstream_read_position",
    "downstream_rank",
    "downstream_ref_position",
    "downstream_read_sequence_ID",
    "downstream_read_position",
    "interval difference(%)",
    "seq_chromosome",
    "read_interval",
    "ref_interval",
]


def _first_present(
    status: list[bool], positions: list[dict], aligns: list[dict], genome_id: str, from_end: bool
):
    """Outermost flank gene the assembly aligns to: upstream counts from the far end (index 0),
    downstream from the far end (index -1).
    """
    n = len(status)
    for k in range(1, n + 1):
        idx = -k if from_end else k - 1
        if status[idx]:
            seq_ids, by_seq = [], {}
            for entry in aligns[idx]["seq_info"]:
                if entry["Genome_accession"] == genome_id:
                    seq_ids.append(entry["seq_ID"])
                    by_seq[entry["seq_ID"]] = entry  # one entry per contig assumed (thesis code)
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
        sel = dict.fromkeys(_LOCI_KEYS, False)
        up = _first_present(status["upstream_status"], up_positions, up_align, genome_id, from_end=False)
        if up:
            sel["upstream_rank"], sel["upstream_ref_position"] = up[0], up[1]
            sel["upstream_read_sequence_ID"], sel["upstream_read_position"] = up[2], up[3]
        down = _first_present(
            status["downstream_status"], down_positions, down_align, genome_id, from_end=True
        )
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
        seq = list(common)[0]  # one shared contig assumed (thesis code)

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
    return {
        g: s
        for g, s in loci.items()
        if s["interval difference(%)"] is not False and s["interval difference(%)"] < max_difference_pct
    }


def group_loci(window: dict, alignment: dict, max_difference_pct: float) -> dict:
    """Anchors of the assemblies of both allele groups, filtered on the interval difference."""
    status = group_status(alignment)
    return {
        "ref_up_down_loci": filter_loci(
            flank_loci(status["ref_allele"], window, alignment), max_difference_pct
        ),
        "diver_up_down_loci": filter_loci(
            flank_loci(status["diver_allele"], window, alignment), max_difference_pct
        ),
    }


def group_sizes_ok(name: str, loci: dict, minimal_alignment: float, minimal_group: float, drop) -> bool:
    """The group-size checks of a region; calls ``drop(reason, detail)`` and returns False when one fails."""
    n_ref = len(loci["ref_up_down_loci"])
    n_div = len(loci["diver_up_down_loci"])
    if n_ref == 0 or n_div == 0:
        log.info("%s dropped: an allele group is empty (ref %d, divergent %d)", name, n_ref, n_div)
        drop("empty allele group", f"ref {n_ref}, divergent {n_div}")
        return False
    if n_ref + n_div < minimal_alignment:
        log.info("%s dropped: %d assemblies with both flanks < %.2f", name, n_ref + n_div, minimal_alignment)
        drop("too few assemblies", f"{n_ref + n_div} < {minimal_alignment:.2f}")
        return False
    if n_ref < minimal_group or n_div < minimal_group:
        log.info("%s dropped: group size ref %d / divergent %d < %.2f", name, n_ref, n_div, minimal_group)
        drop("small allele group", f"ref {n_ref}, divergent {n_div}, minimum {minimal_group:.2f}")
        return False
    return True


@dataclass(frozen=True)
class FlankSettings:
    """The ``flanks`` settings of a run, with the fractions of N turned into numbers of assemblies."""

    up_num: int
    down_num: int
    flank_cutoff: float  # minimum mean flank depth
    depth_rule: str  # "either" or "both"
    minimal_alignment: float  # minimum assemblies with usable flanks on both sides
    minimal_group: float  # minimum size of each allele group
    min_read_length_fraction: float
    max_difference_pct: float
    group_by: str
    group_min_coverage: float

    @classmethod
    def from_config(cls, cfg: dict, genome_num: int) -> FlankSettings:
        fl = cfg["flanks"]
        # thesis code: flank depth cutoff = depth.lower_fraction x N, group minimum = min_alignment_fraction x N
        # / 3. Both are separate settings now (defaults 0.2 and 0.1 give the same numbers).
        return cls(
            up_num=int(fl["upstream_genes"]),
            down_num=int(fl["downstream_genes"]),
            flank_cutoff=genome_num * fl["min_depth_fraction"],
            depth_rule=fl["depth_rule"],
            minimal_alignment=genome_num * fl["min_alignment_fraction"],
            minimal_group=genome_num * fl["min_group_fraction"],
            min_read_length_fraction=fl["min_read_length_fraction"],
            max_difference_pct=fl["max_interval_difference_pct"],
            group_by=fl["group_by"],
            group_min_coverage=fl["group_min_coverage"],
        )


def window_problem(window: dict, gene_depth_by_id: dict, settings: FlankSettings) -> tuple[str, str] | None:
    """(reason, detail) when a flank window cannot be used: no flank genes on one side (the region is at a
    sequence end) or the mean flank depth is too low; None when it can be used.
    """
    if not window["upstream_position"] or not window["downstream_position"]:
        side = "upstream" if not window["upstream_position"] else "downstream"
        return "at sequence end", f"no {side} flank genes"
    if not flank_depth_ok(window, gene_depth_by_id, settings.flank_cutoff, settings.depth_rule):
        sides = "on both sides" if settings.depth_rule == "either" else "on at least one side"
        return "flank depth", f"mean flank depth < {settings.flank_cutoff:.2f} {sides}"
    return None


def flank_alignments(
    window: dict, bam_path: str, involved: list[str], uninvolved: list[str], min_length_fraction: float
) -> dict:
    """Same structure as ``region_alignments``, with the two allele groups given."""

    def at(pos):
        return alignments_at(
            bam_path, pos["seq_ID"], pos["start"], pos["end"], min_length_fraction=min_length_fraction
        )

    return {
        "position_assembly": {"involved_assembly": involved, "uninvolved_assembly": uninvolved},
        "upstream_position_assembly": [at(p) for p in window["upstream_position"]],
        "downstream_position_assembly": [at(p) for p in window["downstream_position"]],
    }


def analyze_candidates(
    candidate_merge: dict,
    annotation_sorted: dict,
    gene_depth_data: list[dict],
    bam_path: str,
    all_assemblies: list[str],
    cfg: dict,
    genome_num: int,
    dropped_log: list | None = None,
) -> list[dict]:
    """Run the flank analysis for every merged candidate region; returns the kept regions. Regions that
    are dropped are appended to ``dropped_log`` with the reason (phase 3).
    """
    settings = FlankSettings.from_config(cfg, genome_num)
    feature_type = cfg["annotation"]["type_ref"]  # stored as "type" (thesis code passes the RefSeq type)
    depth_by_id = by_id(gene_depth_data)

    summary, dropped = [], {}
    if dropped_log is None:
        dropped_log = []

    for seq_id, candidates in candidate_merge.items():
        for candidate in candidates:
            name = candidate["region_name"]
            record = {
                "genomic_region": name,
                "seq_ID": seq_id,
                "start": candidate["start"],
                "end": candidate["end"],
            }

            def drop(reason, detail="", record=record):
                dropped[reason] = dropped.get(reason, 0) + 1
                dropped_log.append({**record, "reason": reason, "detail": detail})

            window = flank_window(
                seq_id,
                candidate["start"],
                candidate["end"],
                annotation_sorted,
                settings.up_num,
                settings.down_num,
                feature_type,
                candidate.get("start_gene"),
                candidate.get("end_gene"),
            )
            if window is None:
                drop("not found in annotation")
                continue
            problem = window_problem(window, depth_by_id, settings)
            if problem:
                log.info("%s dropped: %s (%s)", name, *problem)
                drop(*problem)
                continue
            alignment = region_alignments(
                window,
                bam_path,
                all_assemblies,
                settings.min_read_length_fraction,
                settings.group_by,
                settings.group_min_coverage,
            )
            loci = group_loci(window, alignment, settings.max_difference_pct)
            if not group_sizes_ok(name, loci, settings.minimal_alignment, settings.minimal_group, drop):
                continue
            summary.append({"region_name": name, "position_info": window, "up_down_loci": loci})

    log.info("%d candidate regions kept; dropped: %s", len(summary), dropped or "none")
    return summary
