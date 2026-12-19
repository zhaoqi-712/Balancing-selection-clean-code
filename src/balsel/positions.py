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
    """Write an object as indented JSON (UTF-8); the folder is created.

    Args:
        obj: the object, e.g. the region summary.
        path: output file.

    Returns:
        ``path``.
    """
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, indent=4, ensure_ascii=False)
    return path


def load_json(path: str):
    """Read a JSON file.

    Args:
        path: the file.
    """
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


# --- alignments at one reference interval ---------------------------------------------------------


def accession_of(contig_name: str) -> str:
    """Assembly accession of a contig in the BAM file: its first two "_"-separated fields.

    For example "GCA_000001.1" of "GCA_000001.1_ASM1v1_contig_7"; ``download.prefix_fasta_headers`` adds that
    prefix to every contig.

    Args:
        contig_name: the contig (query) name of an alignment.
    """
    parts = contig_name.split("_")
    return f"{parts[0]}_{parts[1]}"


def read_coordinate(read, position: int) -> int:
    """Coordinate on the assembly contig that aligns to a reference position.

    Walks the CIGAR string up to the reference position, counting insertions, deletions and clipped bases;
    for a reverse alignment the coordinate is counted from the other end of the contig.

    Args:
        read: the alignment (``pysam.AlignedSegment``).
        position: reference position, a start or end coordinate of a gene from the GFF annotation.

    Returns:
        The 1-based contig coordinate.
    """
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
    """Assembly alignments over a reference interval, with the matching interval on each contig.

    Only alignments that cover the whole interval (``full_cover``) and whose aligned length on the assembly is
    at least ``min_length_fraction`` of the interval are kept. The full contig name is kept as its ID (B2).

    Args:
        bam_path: sorted, indexed BAM file of all assemblies.
        seq: reference sequence name.
        start: start of the interval on the reference.
        end: end of the interval on the reference.
        full_cover: keep only alignments that span the whole interval.
        min_length_fraction: minimum aligned length on the contig, as a fraction of the interval length
            (``flanks.min_read_length_fraction``).

    Returns:
        {"pos_info": the interval, "seq_info": [one dict per alignment: Genome_accession, seq_ID (contig),
        start, end (on the contig), orientation]}.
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
    """Accessions with an alignment, in alignment order; an accession can repeat.

    Args:
        align_info: output of ``alignments_at``.
    """
    return [s["Genome_accession"] for s in align_info["seq_info"]]


def not_aligned_assemblies(aligned: list[str], all_assemblies: list[str]) -> list[str]:
    # set difference as in the thesis code; the order depends on PYTHONHASHSEED (fixed to 0 by the CLI)
    """Assemblies of the run without an alignment.

    The set difference is taken as in the thesis code, so the order depends on PYTHONHASHSEED (fixed to 0 by
    the command line).

    Args:
        aligned: accessions with an alignment.
        all_assemblies: every accession of the run.
    """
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
    """The ``up_num`` genes before a region's first gene and the ``down_num`` genes after its last gene.

    B24 fix (phase 3): the first and last genes are found by their IDs in the sorted annotation, so the window
    is right at the ends of a sequence and when genes overlap. The thesis code located them by comparing
    coordinates, which returned no window when the region started at the first gene of a sequence (the region
    was dropped with a "not found" warning) and gave a downstream window that held the candidate gene itself
    when the region ended at the last gene (P2-N1). Without gene IDs the region is located by coordinates as
    before.

    Args:
        sequence_id: reference sequence of the region.
        start: start of the region.
        end: end of the region.
        annotation_sorted: {seq_ID: [gene, ...]} sorted by start (AUGUSTUS annotation).
        up_num: number of upstream flank genes (``flanks.upstream_genes``).
        down_num: number of downstream flank genes (``flanks.downstream_genes``).
        feature_type: stored as "type" in the window (the thesis code stores the RefSeq type).
        start_gene: ID of the region's first gene; None to locate the region by coordinates.
        end_gene: ID of the region's last gene; None to locate the region by coordinates.

    Returns:
        {"position", "type", "upstream_position" (genes), "downstream_position" (genes)}, or None when the
        region's genes are not in the annotation.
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
    """Whether the flank genes are aligned deeply enough.

    The mean depth of the flank genes must be >= ``cutoff`` on one side (rule "either", the thesis code) or on
    both sides ("both"). The mean is taken over the flank genes that exist, which is fewer than the configured
    number near a sequence end (P3-Q3; the thesis code always divided by the configured number). A side
    without flank genes never passes.

    Args:
        window: flank window (``flank_window``).
        gene_depth_by_id: {gene ID: depth row} of the mean depth per gene.
        cutoff: minimum mean depth (number of assemblies).
        rule: "either" or "both".
    """

    def mean_ok(positions):
        """Whether the mean depth of these flank genes reaches the cutoff (False without genes).

        Args:
            positions: the flank genes of one side.
        """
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
    """Accessions whose alignments together cover at least ``min_coverage`` of a reference interval.

    Every alignment counts, also when the assembly's sequence is split over several alignments (contig break,
    indel, rearrangement); overlapping alignments are merged first.

    Args:
        bam_path: sorted, indexed BAM file of all assemblies.
        seq: reference sequence name.
        start: start of the interval (1-based, inclusive).
        end: end of the interval (1-based, inclusive).
        min_coverage: covered fraction needed (``flanks.group_min_coverage``).

    Returns:
        The accessions, in order of their first alignment.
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
    """Allele groups of a region and the alignments of every assembly at each flank gene.

    Args:
        window: flank window of the region (``flank_window``).
        bam_path: sorted, indexed BAM file of all assemblies.
        all_assemblies: every accession of the run.
        min_length_fraction: ``flanks.min_read_length_fraction`` (see ``alignments_at``).
        group_by: "region": an assembly is in the reference group when one alignment covers the whole region
            (thesis rule); "coverage": when its alignments together cover ``min_coverage`` of it.
        min_coverage: ``flanks.group_min_coverage``, used with group_by "coverage".

    Returns:
        The structure of ``flank_alignments``.
    """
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
    """For each flank gene: whether the assembly has an alignment there.

    Args:
        assembly: the accession.
        alignments: ``alignments_at`` results, one per flank gene.
    """
    return [assembly in [s["Genome_accession"] for s in a["seq_info"]] for a in alignments]


def group_status(alignment: dict) -> dict:
    """For each assembly of each allele group: is it aligned at each upstream and downstream flank gene?

    Args:
        alignment: output of ``region_alignments`` or ``flank_alignments``.

    Returns:
        {"ref_allele": {accession: status}, "diver_allele": {accession: status}}, where a status has the lists
        "upstream_status" and "downstream_status" of booleans.
    """
    up = alignment["upstream_position_assembly"]
    down = alignment["downstream_position_assembly"]

    def status(assemblies):
        """Flank presence of each assembly of one group.

        Args:
            assemblies: accessions of the group.
        """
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
    """The outermost flank gene of one side that the assembly aligns to.

    Args:
        status: presence of the assembly at each flank gene of the side (``_presence``).
        positions: the flank genes of the side.
        aligns: ``alignments_at`` results of the side, one per flank gene.
        genome_id: the accession.
        from_end: search from the last gene (downstream side) instead of the first (upstream side).

    Returns:
        (number of genes checked, the reference gene, the assembly's contig IDs there, {contig ID: alignment}),
        or None when the assembly aligns to none of them.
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
    """Per assembly: its outermost aligned flank genes, the contig they share and the interval lengths.

    Assemblies without aligned flank genes on both sides, or whose two sides lie on different contigs, are left
    out.

    Args:
        group: {accession: status} of one allele group (``group_status``).
        window: flank window of the region.
        alignment: output of ``region_alignments`` or ``flank_alignments``.

    Returns:
        {accession: dict with the keys of ``_LOCI_KEYS``}.
    """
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
    """Keep the assemblies whose interval differs from the reference by less than ``max_difference_pct``.

    Args:
        loci: output of ``flank_loci``.
        max_difference_pct: ``flanks.max_interval_difference_pct``.
    """
    return {
        g: s
        for g, s in loci.items()
        if s["interval difference(%)"] is not False and s["interval difference(%)"] < max_difference_pct
    }


def group_loci(window: dict, alignment: dict, max_difference_pct: float) -> dict:
    """Anchors of the assemblies of both allele groups, filtered on the interval difference.

    Args:
        window: flank window of the region.
        alignment: output of ``region_alignments`` or ``flank_alignments``.
        max_difference_pct: ``flanks.max_interval_difference_pct``.

    Returns:
        {"ref_up_down_loci": ..., "diver_up_down_loci": ...}, each as from ``filter_loci``.
    """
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
    """The group-size checks of a region; calls ``drop(reason, detail)`` and returns False when one fails.

    Args:
        name: region name, for the log.
        loci: output of ``group_loci``.
        minimal_alignment: minimum number of assemblies in both groups together.
        minimal_group: minimum size of each group.
        drop: function that records a dropped region, called as ``drop(reason, detail)``.
    """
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
        """The flank settings of a run.

        Args:
            cfg: the run settings (uses the ``flanks`` section).
            genome_num: number of assemblies N, to turn the fractions into numbers.
        """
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
    """Why a flank window cannot be used, or None when it can.

    It cannot be used when one side has no flank genes (the region is at a sequence end) or when the mean
    flank depth is too low (``flank_depth_ok``).

    Args:
        window: flank window of the region.
        gene_depth_by_id: {gene ID: depth row} of the mean depth per gene.
        settings: the flank settings of the run.

    Returns:
        (reason, detail) for the table of dropped regions, or None.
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
    """Alignments at each flank gene for two given allele groups.

    Args:
        window: flank window of the region.
        bam_path: sorted, indexed BAM file of all assemblies.
        involved: accessions of the reference allele group.
        uninvolved: accessions of the divergent allele group.
        min_length_fraction: ``flanks.min_read_length_fraction`` (see ``alignments_at``).

    Returns:
        {"position_assembly": {"involved_assembly", "uninvolved_assembly"}, "upstream_position_assembly": [one
        ``alignments_at`` result per upstream gene], "downstream_position_assembly": [...]}.
    """

    def at(pos):
        """Alignments at one flank gene.

        Args:
            pos: the flank gene (seq_ID, start, end).
        """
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
    """Flank and allele-group analysis of every merged candidate region.

    Args:
        candidate_merge: {seq_ID: [merged region, ...]} (``merge.candidate_regions``).
        annotation_sorted: {seq_ID: [gene, ...]} of the AUGUSTUS annotation, sorted.
        gene_depth_data: mean depth per gene (``merge.read_depth_table``).
        bam_path: sorted, indexed BAM file of all assemblies.
        all_assemblies: every accession of the run.
        cfg: the run settings.
        genome_num: number of assemblies N.
        dropped_log: list that receives one row per dropped region (reason and detail); None to not keep them.

    Returns:
        The kept regions: [{"region_name", "position_info" (flank window), "up_down_loci"}].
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
                """Record a dropped region.

                Args:
                    reason: short reason, e.g. "flank depth".
                    detail: numbers behind the reason.
                    record: region name and position (bound when the function is defined).
                """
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
