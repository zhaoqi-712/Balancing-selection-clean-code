"""Insertions relative to the reference: breakpoints, insertion sites and their flank analysis.

The depth signal misses a locus where the divergent allele is an insertion: the extra sequence has no
reference bases, so the depth does not drop. Here the unit is the gap between two reference bases.

1. ``scan_insertions``: every insertion of at least ``min_length`` bp in an assembly, found either as an
   ``I`` operation in one alignment or as two alignments of one contig (primary and supplementary) that
   meet on the reference (within ``max_gap`` bp) but are separated on the contig.
2. ``cluster_sites``: breakpoints of different assemblies within ``window`` bp are one insertion site.
3. ``site_states``: per site, the **reference** assemblies are those with one alignment that runs through
   the site (``window`` bp on both sides) without an insertion of at least ``min_length`` there. Like the
   depth at a reference base, their number is the signal: a site is a candidate when it lies between
   lo*N and hi*N. Counting the reference assemblies, not the insertion carriers, keeps sites where the
   carriers have different insertion sequences (several haplotypes).
4. ``analyze_sites``: the flank and group checks of ``positions``; the divergent group is every assembly
   that is not a reference assembly, as in the depth analysis.
"""

from __future__ import annotations

import csv
import itertools
import os
import statistics
from dataclasses import dataclass, field

import pysam

from . import positions
from .log import get_logger
from .merge import by_id
from .positions import accession_of

log = get_logger("insertions")

_CLIP = (4, 5)
_QUERY_OPS = (0, 1, 7, 8)  # M, I, =, X: consume the query inside the alignment
_REF_OPS = (0, 2, 3, 7, 8)  # M, D, N, =, X: consume the reference


@dataclass
class Event:
    """An insertion of ``length`` bp after reference base ``pos`` (1-based) in one assembly."""

    accession: str
    seq: str
    pos: int
    length: int
    kind: str  # "cigar" or "split"
    contig: str


@dataclass
class Site:
    """Insertion breakpoints of several assemblies at one place of the reference."""

    seq: str
    start: int  # first and last breakpoint (1-based base before the insertion)
    end: int
    events: list[Event] = field(default_factory=list)
    reference: list[str] = field(default_factory=list)
    insertion: list[str] = field(default_factory=list)
    row: dict | None = None  # the table row, when the site was read from insertion_sites.tsv

    @property
    def name(self) -> str:
        """Site name "<seq>:<first breakpoint>-<last breakpoint>"."""
        return f"{self.seq}:{self.start}-{self.end}"

    def lengths(self) -> list[int]:
        """Longest insertion per carrier assembly, sorted."""
        best: dict[str, int] = {}
        for e in self.events:
            best[e.accession] = max(best.get(e.accession, 0), e.length)
        return sorted(best.values())


def _contig_interval(read) -> tuple[int, int]:
    """0-based half-open interval of the aligned part of a contig, on its forward strand.

    Args:
        read: the alignment (``pysam.AlignedSegment``); hard and soft clips count as contig bases.
    """
    cigar = read.cigartuples
    lead = cigar[0][1] if cigar[0][0] in _CLIP else 0
    if len(cigar) > 1 and cigar[0][0] in _CLIP and cigar[1][0] in _CLIP:
        lead += cigar[1][1]
    trail = cigar[-1][1] if cigar[-1][0] in _CLIP else 0
    if len(cigar) > 1 and cigar[-1][0] in _CLIP and cigar[-2][0] in _CLIP:
        trail += cigar[-2][1]
    aligned = sum(n for op, n in cigar if op in _QUERY_OPS)
    total = lead + aligned + trail
    if read.is_reverse:
        return total - lead - aligned, total - lead
    return lead, lead + aligned


def cigar_insertions(read, min_length: int) -> list[tuple[int, int]]:
    """Insertions of at least ``min_length`` bp inside one alignment (CIGAR ``I`` operations).

    Args:
        read: the alignment.
        min_length: minimum insertion length.

    Returns:
        [(reference base before the insertion, 1-based; length)].
    """
    out, ref = [], read.reference_start  # ref: 0-based next reference base
    for op, n in read.cigartuples:
        if op == 1 and n >= min_length:
            out.append((ref, n))  # 0-based next base == 1-based base before
        if op in _REF_OPS:
            ref += n
    return out


def scan_insertions(bam_path: str, min_length: int, max_gap: int) -> list[Event]:
    """All insertions of at least ``min_length`` bp in all assemblies.

    An insertion is either an ``I`` operation in one alignment, or two alignments of one contig (same strand)
    that meet on the reference (within ``max_gap`` bp) but are separated on the contig.

    Args:
        bam_path: BAM file of all assemblies.
        min_length: minimum insertion length (``insertions.min_length``).
        max_gap: largest reference gap or overlap between two alignments of one contig at an insertion
            (``insertions.breakpoint_window``).

    Returns:
        The insertions, sorted by sequence, position and accession.
    """
    events: list[Event] = []
    segments: dict[str, list] = {}
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for read in bam.fetch(until_eof=True):
            if read.is_unmapped or read.is_secondary:
                continue
            acc = accession_of(read.query_name)
            for pos, length in cigar_insertions(read, min_length):
                events.append(Event(acc, read.reference_name, pos, length, "cigar", read.query_name))
            qs, qe = _contig_interval(read)
            segments.setdefault(read.query_name, []).append(
                (read.reference_name, read.reference_start, read.reference_end, qs, qe, read.is_reverse)
            )
    for contig, segs in segments.items():
        acc = accession_of(contig)
        segs.sort()
        for a, b in itertools.pairwise(segs):
            if a[0] != b[0] or a[5] != b[5]:
                continue
            ref_gap = b[1] - a[2]
            if abs(ref_gap) > max_gap:
                continue
            query_gap = (a[3] - b[4]) if a[5] else (b[3] - a[4])
            if query_gap < 0:
                continue  # contig order does not follow the reference order
            net = query_gap - max(ref_gap, 0)
            if net >= min_length:
                events.append(Event(acc, a[0], a[2], net, "split", contig))
    events.sort(key=lambda e: (e.seq, e.pos, e.accession))
    log.info(
        "%d insertions of >= %d bp in %d assemblies",
        len(events),
        min_length,
        len({e.accession for e in events}),
    )
    return events


def write_breakpoints(events: list[Event], path: str) -> str:
    """Per reference base: the number of assemblies with an insertion after it, and their lengths.

    Only bases with at least one insertion are written; columns seq, pos, assemblies, lengths.

    Args:
        events: the insertions (``scan_insertions``).
        path: output file.

    Returns:
        ``path``.
    """
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    by_pos: dict[tuple[str, int], dict[str, int]] = {}
    for e in events:
        d = by_pos.setdefault((e.seq, e.pos), {})
        d[e.accession] = max(d.get(e.accession, 0), e.length)
    with open(path, "w", encoding="utf-8") as fh:
        for (seq, pos), d in sorted(by_pos.items()):
            fh.write(f"{seq}\t{pos}\t{len(d)}\t{','.join(str(v) for v in sorted(d.values()))}\n")
    return path


def cluster_sites(events: list[Event], window: int) -> list[Site]:
    """Group breakpoints that lie at most ``window`` bp apart (chained) into sites.

    Args:
        events: the insertions, sorted by sequence and position.
        window: largest distance between neighbouring breakpoints of one site.
    """
    sites: list[Site] = []
    for e in events:
        last = sites[-1] if sites else None
        if last and last.seq == e.seq and e.pos - last.end <= window:
            last.end = max(last.end, e.pos)
            last.events.append(e)
        else:
            sites.append(Site(e.seq, e.pos, e.pos, [e]))
    return sites


def site_states(bam_path: str, sites: list[Site], window: int) -> None:
    """Fill in the reference and the insertion assemblies of every site.

    A reference assembly has one alignment that runs through the site +/- ``window`` and no insertion there;
    an insertion assembly has an insertion event at the site.

    Args:
        bam_path: sorted, indexed BAM file of all assemblies.
        sites: the sites; ``reference`` and ``insertion`` are set in place.
        window: margin a reference alignment must extend past the site.
    """
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for site in sites:
            carriers = sorted({e.accession for e in site.events})
            lo, hi = max(0, site.start - window), site.end + window  # 0-based [lo, hi)
            spanning = set()
            for read in bam.fetch(site.seq, lo, hi):
                if read.is_unmapped or read.is_secondary:
                    continue
                if read.reference_start <= lo and read.reference_end >= hi:
                    spanning.add(accession_of(read.query_name))
            site.insertion = carriers
            site.reference = sorted(spanning - set(carriers))


SITE_COLUMNS = [
    "site",
    "seq_ID",
    "start",
    "end",
    "reference_assemblies",
    "insertion_assemblies",
    "min_length",
    "median_length",
    "max_length",
    "split_events",
    "cigar_events",
]


def site_row(site: Site) -> dict:
    """Table row of a site (the columns of ``SITE_COLUMNS``).

    Args:
        site: the site, with its events.
    """
    lengths = site.lengths()
    return {
        "site": site.name,
        "seq_ID": site.seq,
        "start": site.start,
        "end": site.end,
        "reference_assemblies": len(site.reference),
        "insertion_assemblies": len(site.insertion),
        "min_length": lengths[0],
        "median_length": statistics.median(lengths),
        "max_length": lengths[-1],
        "split_events": sum(e.kind == "split" for e in site.events),
        "cigar_events": sum(e.kind == "cigar" for e in site.events),
    }


def write_sites(sites: list[Site], path: str) -> str:
    """Write the table of insertion sites (``SITE_COLUMNS`` plus the reference and insertion accessions).

    Args:
        sites: the sites.
        path: output TSV file.

    Returns:
        ``path``.
    """
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(
            fh, SITE_COLUMNS + ["reference", "insertion"], delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for s in sites:
            writer.writerow(
                {**site_row(s), "reference": ",".join(s.reference), "insertion": ",".join(s.insertion)}
            )
    log.info("%d insertion sites written to %s", len(sites), path)
    return path


def read_sites(path: str) -> list[Site]:
    """Read the table written by ``write_sites``; every site keeps its table row as ``row``.

    Args:
        path: the TSV file.
    """
    sites = []
    with open(path, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            site = Site(row["seq_ID"], int(row["start"]), int(row["end"]))
            site.reference = [a for a in row["reference"].split(",") if a]
            site.insertion = [a for a in row["insertion"].split(",") if a]
            site.row = {k: row[k] for k in SITE_COLUMNS}
            sites.append(site)
    return sites


def scan(bam_path: str, breakpoints_out: str, sites_out: str, min_length: int, window: int) -> list[Site]:
    """Find all insertion sites with their reference and insertion assemblies, and write both tables.

    Args:
        bam_path: sorted, indexed BAM file of all assemblies.
        breakpoints_out: output file of ``write_breakpoints``.
        sites_out: output file of ``write_sites``.
        min_length: minimum insertion length.
        window: ``insertions.breakpoint_window`` (see ``scan_insertions``, ``cluster_sites``, ``site_states``).

    Returns:
        The sites.
    """
    events = scan_insertions(bam_path, min_length, window)
    write_breakpoints(events, breakpoints_out)
    sites = cluster_sites(events, window)
    site_states(bam_path, sites, window)
    write_sites(sites, sites_out)
    return sites


# --- regions around a site ----------------------------------------------------------------------------


def host_genes(site: Site, features: list[dict]) -> list[int]:
    """Indices of the genes that contain the site.

    Args:
        site: the insertion site.
        features: the genes of the site's sequence, sorted by start.
    """
    return [i for i, f in enumerate(features) if f["start"] <= site.start and f["end"] > site.end]


def site_window(site: Site, annotation_sorted: dict, up_num: int, down_num: int, feature_type: str):
    """Region name and flank window of a site.

    Inside a gene the region is that gene (or the genes that contain the site), as for a candidate gene;
    between genes it is the site itself, named "<gene before>-<gene after>", and the two neighbouring genes
    are the first flank genes.

    Args:
        site: the insertion site.
        annotation_sorted: {seq_ID: [gene, ...]} of the AUGUSTUS annotation, sorted.
        up_num: number of upstream flank genes.
        down_num: number of downstream flank genes.
        feature_type: stored as "type" in the window.

    Returns:
        (region name, flank window as from ``positions.flank_window``).
    """
    features = annotation_sorted.get(site.seq, [])
    hosts = host_genes(site, features)
    if hosts:
        first, last = hosts[0], hosts[-1]
        start, end = features[first]["start"], max(features[i]["end"] for i in hosts)
        name = features[first]["id"] if first == last else f"{features[first]['id']}-{features[last]['id']}"
        upstream = features[max(0, first - up_num) : first]
        downstream = features[last + 1 : last + 1 + down_num]
    else:
        j = next((i for i, f in enumerate(features) if f["start"] > site.end), len(features))
        upstream = features[max(0, j - up_num) : j]
        downstream = features[j : j + down_num]
        start, end = site.start, site.end + 1
        before = upstream[-1]["id"] if upstream else "start"
        after = downstream[0]["id"] if downstream else "end"
        name = f"{before}-{after}"
    window = {
        "position": {"seq_ID": site.seq, "start": start, "end": end},
        "type": feature_type,
        "upstream_position": list(upstream),
        "downstream_position": list(downstream),
    }
    return name, window


def regions_between_genes(summary: list[dict]) -> list[str]:
    """Names of the kept regions whose site lies between genes.

    The InterPro step uses their two named (neighbouring) genes as anchors, so that only the inserted genes
    count as idiomorph genes.

    Args:
        summary: the kept insertion regions (``analyze_sites``).
    """
    return [item["region_name"] for item in summary if item["insertion_location"] == "between genes"]


def candidate_sites(sites: list[Site], lower: float, upper: float) -> list[Site]:
    """Sites whose number of reference assemblies lies in [lower, upper] (the depth window).

    Args:
        sites: all sites.
        lower: lower end of the window (number of assemblies).
        upper: upper end of the window.
    """
    return [s for s in sites if lower <= len(s.reference) <= upper]


def site_location(site: Site, annotation_augustus: dict, annotation_refseq: dict | None = None) -> str:
    """Return "in gene" when an AUGUSTUS or a RefSeq gene contains the site, otherwise "between genes".

    A site right before a gene start or right after a gene end is between genes. A site in a RefSeq gene that
    AUGUSTUS split or missed is in a gene: its region keeps the two neighbouring AUGUSTUS genes as candidate
    genes (annotated in both groups), not as anchors.

    Args:
        site: the insertion site.
        annotation_augustus: {seq_ID: [gene, ...]} of the AUGUSTUS annotation, sorted.
        annotation_refseq: the same for the RefSeq annotation; None to use AUGUSTUS only.
    """
    for annotation in (annotation_augustus, annotation_refseq or {}):
        if host_genes(site, annotation.get(site.seq, [])):
            return "in gene"
    return "between genes"


def analyze_sites(
    sites: list[Site],
    annotation_sorted: dict,
    gene_depth_data: list[dict],
    bam_path: str,
    all_assemblies: list[str],
    cfg: dict,
    genome_num: int,
    dropped_log: list,
    annotation_refseq: dict | None = None,
) -> list[dict]:
    """Flank and allele-group checks of ``positions.analyze_candidates`` for the candidate insertion sites.

    The reference group is the site's reference assemblies, the divergent group every other assembly. Of
    several sites in one region the most reference-balanced one is kept.

    Args:
        sites: candidate sites (``candidate_sites``).
        annotation_sorted: {seq_ID: [gene, ...]} of the AUGUSTUS annotation, sorted.
        gene_depth_data: mean depth per gene (``merge.read_depth_table``).
        bam_path: sorted, indexed BAM file of all assemblies.
        all_assemblies: every accession of the run.
        cfg: the run settings.
        genome_num: number of assemblies N.
        dropped_log: list that receives one row per dropped site.
        annotation_refseq: RefSeq genes (sorted), used only to decide whether a site lies in a gene.

    Returns:
        The kept regions, sorted by position, with "insertion_site" and "insertion_location" added.
    """
    settings = positions.FlankSettings.from_config(cfg, genome_num)
    minimal_carriers = genome_num * cfg["insertions"]["min_carrier_fraction"]
    feature_type = cfg["annotation"]["type_ref"]
    depth_by_id = by_id(gene_depth_data)
    summary, seen, dropped = [], {}, {}

    # most reference-balanced sites first, so that of two sites in one region the clearer one is kept
    order = sorted(sites, key=lambda s: (abs(len(s.reference) - genome_num / 2), s.seq, s.start))
    for site in order:
        name, window = site_window(site, annotation_sorted, settings.up_num, settings.down_num, feature_type)
        record = {"genomic_region": name, "seq_ID": site.seq, "start": site.start, "end": site.end}

        def drop(reason, detail="", record=record, site_name=site.name):
            """Record a dropped site.

            Args:
                reason: short reason.
                detail: numbers behind the reason.
                record: region name and position (bound when the function is defined).
                site_name: the site's name (bound when the function is defined).
            """
            dropped[reason] = dropped.get(reason, 0) + 1
            dropped_log.append(
                {**record, "reason": reason, "detail": f"site {site_name}; {detail}".rstrip("; ")}
            )

        if name in seen:
            drop("same region as another site", f"kept site {seen[name]}")
            continue
        problem = positions.window_problem(window, depth_by_id, settings)
        if problem:
            drop(*problem)
            continue
        reference = list(site.reference)
        reference_set = set(reference)
        divergent = [a for a in all_assemblies if a not in reference_set]
        alignment = positions.flank_alignments(
            window, bam_path, reference, divergent, settings.min_read_length_fraction
        )
        loci = positions.group_loci(window, alignment, settings.max_difference_pct)
        if not positions.group_sizes_ok(name, loci, settings.minimal_alignment, settings.minimal_group, drop):
            continue
        carriers = len(set(loci["diver_up_down_loci"]) & set(site.insertion))
        if carriers < minimal_carriers:
            drop("few insertion carriers", f"{carriers} carriers with anchors < {minimal_carriers:.2f}")
            continue
        seen[name] = site.name
        location = site_location(site, annotation_sorted, annotation_refseq)
        summary.append(
            {
                "region_name": name,
                "position_info": window,
                "up_down_loci": loci,
                "insertion_site": site.row if site.row is not None else site_row(site),
                "insertion_location": location,
            }
        )
    summary.sort(
        key=lambda item: (
            item["position_info"]["position"]["seq_ID"],
            item["position_info"]["position"]["start"],
        )
    )
    log.info("%d insertion regions kept; dropped: %s", len(summary), dropped or "none")
    return summary
