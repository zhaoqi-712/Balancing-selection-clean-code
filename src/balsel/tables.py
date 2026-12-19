"""Result tables: genes per candidate region, final candidate genes, statistics files.

Ported from legacy ``make_outputs.py`` (find_region_gene, extract_candidates) and ``sta_summary.py``.
"""

from __future__ import annotations

import csv
import os
import shutil
from collections import Counter

import pandas as pd

from .log import get_logger

log = get_logger("tables")


def region_genes(
    summary: list[dict], annotation_refseq: dict, annotation_augustus: dict, region_csv: str, refseq_txt: str
) -> list[list]:
    """Write the RefSeq and AUGUSTUS genes of every kept region, and the list of all RefSeq genes in them.

    P2-R4 fix (phase 3): a gene is listed when it overlaps the region. The thesis code required its start or
    its end to lie inside the region, so a gene that contains the whole region was missed.

    Args:
        summary: the kept regions (``positions.analyze_candidates`` or ``insertions.analyze_sites``).
        annotation_refseq: {seq_ID: [gene, ...]} of the RefSeq annotation, sorted.
        annotation_augustus: the same for the AUGUSTUS annotation.
        region_csv: output CSV, one row per region.
        refseq_txt: output text file with the sorted RefSeq gene IDs (input for a GO analysis).

    Returns:
        The CSV rows.
    """
    os.makedirs(os.path.dirname(region_csv), exist_ok=True)
    os.makedirs(os.path.dirname(refseq_txt), exist_ok=True)
    rows, all_refseq = [], []
    for item in summary:
        name = item["region_name"]
        pos = item["position_info"]["position"]
        seq, r_start, r_end = pos["seq_ID"], pos["start"], pos["end"]

        refseq = unique_ids(f for f in annotation_refseq[seq] if _overlaps(f, r_start, r_end))
        all_refseq.extend(refseq)
        augustus = unique_ids(f for f in annotation_augustus[seq] if _overlaps(f, r_start, r_end))
        rows.append(
            [name, seq, r_start, r_end, "|".join(refseq), len(refseq), "|".join(augustus), len(augustus)]
        )

    with open(region_csv, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(
            [
                "genomic_region",
                "region_seq",
                "region_start",
                "region_end",
                "RefSeq_genes",
                "RefSeq_gene_num",
                "Augustus_genes",
                "Augustus_gene_num",
            ]
        )
        writer.writerows(rows)
    with open(refseq_txt, "w", newline="", encoding="utf-8") as fh:
        for gene in sorted(set(all_refseq)):
            fh.write(f"{gene}\n")
    log.info("Genes per region: %s; RefSeq candidate genes: %s", region_csv, refseq_txt)
    return rows


def _overlaps(feature: dict, start: int, end: int) -> bool:
    """Whether a feature overlaps the interval start-end (both inclusive).

    Args:
        feature: dict with "start" and "end".
        start: start of the interval.
        end: end of the interval.
    """
    return feature["start"] <= end and feature["end"] >= start


def write_dropped_regions(rows: list[dict], path: str) -> str:
    """Write the candidate regions that were not kept, with the reason (the thesis code kept no record).

    Args:
        rows: one dict per dropped region with genomic_region, seq_ID, start, end, reason and detail.
        path: output TSV file.

    Returns:
        ``path``.
    """
    cols = ["genomic_region", "seq_ID", "start", "end", "reason", "detail"]
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(cols)
        for row in rows:
            writer.writerow([row[c] for c in cols])
    log.info("%d dropped candidate regions listed in %s", len(rows), path)
    return path


def unique_ids(features) -> list[str]:
    """IDs of the features in order, each once.

    RefSeq annotations of some species (e.g. Neurospora, Botrytis) have several mRNAs per gene with the same
    locus_tag; A. fumigatus has none.

    Args:
        features: iterable of features with an "id".
    """
    ids: list[str] = []
    for feature in features:
        if feature["id"] not in ids:
            ids.append(feature["id"])
    return ids


def reference_genes_overlapping(annotation_sorted: dict, seq: str, start: int, end: int, cds_dict: dict):
    """RefSeq genes that overlap ``seq:start-end``, each once, and their protein IDs.

    Args:
        annotation_sorted: {seq_ID: [gene, ...]} of the RefSeq annotation, sorted.
        seq: reference sequence.
        start: start of the interval.
        end: end of the interval.
        cds_dict: {gene ID: protein ID}; an empty dict gives no protein IDs.

    Returns:
        (gene IDs, protein IDs; "not_found" for a gene without protein).
    """
    genes, cds = [], []
    for feature in annotation_sorted[seq]:
        if end < feature["start"] or feature["end"] < start:
            continue
        if feature["id"] in genes:  # another transcript (mRNA) of the same gene
            continue
        genes.append(feature["id"])
        if not cds_dict:
            continue
        cds.append(cds_dict.get(feature["id"], "not_found"))
    return genes, cds


def chromosome_lengths(fai: str) -> dict:
    """Sequence lengths from a FASTA index.

    Args:
        fai: the ``.fai`` file of the reference.

    Returns:
        {sequence name: length}.
    """
    lengths = {}
    with open(fai) as fh:
        for line in fh:
            fields = line.rstrip().split("\t")
            lengths[fields[0]] = int(fields[1])
    return lengths


def final_candidates(
    summary: list[dict],
    candidate_data: list[dict],
    genome_num: int,
    annotation_refseq: dict,
    cds_dict: dict,
    lengths: dict,
) -> list[dict]:
    """One row per candidate gene (AUGUSTUS) inside a kept region, with the RefSeq genes it overlaps.

    Args:
        summary: the kept regions.
        candidate_data: the candidate gene rows (``merge.candidate_regions``).
        genome_num: number of assemblies N, for the depth ratio.
        annotation_refseq: {seq_ID: [gene, ...]} of the RefSeq annotation, sorted.
        cds_dict: {gene ID: protein ID} (from the ID table).
        lengths: {sequence: length} of the reference.
    """
    rows = []
    for item in summary:
        pos = item["position_info"]["position"]
        seq, r_start, r_end = pos["seq_ID"], pos["start"], pos["end"]
        for row in candidate_data:
            if row["seq_ID"] != seq:
                continue
            if not (r_start <= row["start"] <= r_end or r_start <= row["end"] <= r_end):
                continue
            genes, cds = reference_genes_overlapping(
                annotation_refseq, row["seq_ID"], row["start"], row["end"], cds_dict
            )
            rows.append(
                {
                    "genomic_region": item["region_name"],
                    "id": row.get("id", "."),
                    "RefSeq_genes": genes,
                    "RefSeq_CDS": cds,
                    "RefSeq_genes_number": len(cds),
                    "seq_ID": row.get("seq_ID", "."),
                    "seq_length": lengths[seq],
                    "start": row.get("start", "."),
                    "end": row.get("end", "."),
                    "gene_length": row["end"] - row["start"],
                    "mean_depth": row.get("depth", "."),
                    "depth_ratio (%)": row["depth"] * 100 / genome_num,
                    "gene_info": row,
                }
            )
    return rows


def save_final_candidates(rows: list[dict], output_file: str) -> str:
    """Save result rows as an Excel table; a "gene_info" dict becomes one "key: value, ..." text.

    Args:
        rows: the rows (``final_candidates`` or ``final_insertions``).
        output_file: output .xlsx file.

    Returns:
        ``output_file``.
    """
    out = []
    for item in rows:
        row = item.copy()
        if isinstance(row.get("gene_info"), dict):
            row["gene_info"] = ", ".join(f"{k}: {v}" for k, v in row["gene_info"].items())
        out.append(row)
    os.makedirs(os.path.dirname(output_file), exist_ok=True)
    pd.DataFrame(out).to_excel(output_file, index=False)
    log.info("Final candidate genes saved to %s (%d rows)", output_file, len(out))
    return output_file


# --- statistics (legacy sta_summary.py) ----------------------------------------------------------------


def depth_table_to_csv(txt_file: str, csv_file: str, genome_num: int) -> None:
    """Copy a mean-depth table to CSV with a header and the depth as a percentage of N.

    Args:
        txt_file: output of ``depth.average_depth``.
        csv_file: output CSV file.
        genome_num: number of assemblies N.
    """
    header = [
        "seqid",
        "source",
        "feature",
        "start",
        "end",
        "score",
        "strand",
        "phase",
        "id",
        "mean_depth",
        "covered_bases",
    ]
    with open(txt_file) as fin, open(csv_file, "w", newline="") as fout:
        writer = csv.writer(fout)
        writer.writerow(header + ["depth_percentage"])
        for line in fin:
            line = line.strip()
            if not line:
                continue
            fields = line.split()
            writer.writerow(fields + [float(fields[9]) * 100 / genome_num])


def depth_histogram(base_depth: str, out_csv: str, genome_num: int) -> None:
    """Histogram of the depth per reference position, also as percentages.

    Args:
        base_depth: depth per position (sequence, position, depth).
        out_csv: output CSV: depth, depth_percentage, count, count_percentage.
        genome_num: number of assemblies N.
    """
    counter: Counter = Counter()
    total = 0
    with open(base_depth) as fh:
        for line in fh:
            counter[int(line.split()[2])] += 1
            total += 1
    with open(out_csv, "w") as out:
        out.write("depth,depth_percentage,count,count_percentage\n")
        for d in sorted(counter):
            out.write(f"{d},{d * 100 / genome_num},{counter[d]},{counter[d] * 100 / total}\n")


def write_statistics(paths, genome_num: int) -> None:
    """Write the files for the thesis figures to ``statistics_data/``.

    These are the depth histogram, both depth tables as CSV and copies of the result tables.

    Args:
        paths: the ``Paths`` of the run.
        genome_num: number of assemblies N.
    """
    os.makedirs(paths.statistics, exist_ok=True)
    depth_histogram(paths.base_depth, f"{paths.statistics}/depth_hist.csv", genome_num)
    depth_table_to_csv(paths.region_depth, f"{paths.statistics}/filtered_gene_depth.csv", genome_num)
    depth_table_to_csv(paths.gene_depth, f"{paths.statistics}/all_gene_depth.csv", genome_num)
    for src in (paths.final_candidates_xlsx, paths.region_genes_csv, paths.refseq_candidates_txt):
        shutil.copy(src, paths.statistics)
    log.info("Statistics files written to %s", paths.statistics)


# --- insertion analysis (insertions.enabled) --------------------------------------------------------------


def final_insertions(
    summary: list[dict],
    genome_num: int,
    annotation_refseq: dict,
    cds_dict: dict,
    lengths: dict,
    carriers: dict | None = None,
) -> list[dict]:
    """One row per kept insertion region.

    "location" is the one the InterPro step uses ("in gene" when a RefSeq or AUGUSTUS gene contains the site).
    In a gene, "RefSeq_genes" (the candidate genes, read by the InterPro table) are the RefSeq genes that
    overlap the region's candidate AUGUSTUS gene(s) or contain the site; between genes there are none, and
    "flanking_genes" lists the RefSeq genes that overlap the two neighbouring AUGUSTUS genes.
    "insertion_carriers_with_anchors" counts the divergent-group assemblies with anchors that carry an
    insertion at the site (the rest of the divergent group are assemblies without a continuous reference
    alignment there, e.g. a shorter or different sequence or a contig break).

    Args:
        summary: the kept insertion regions (``insertions.analyze_sites``).
        genome_num: number of assemblies N.
        annotation_refseq: {seq_ID: [gene, ...]} of the RefSeq annotation, sorted.
        cds_dict: {gene ID: protein ID}.
        lengths: {sequence: length} of the reference.
        carriers: {site name: insertion assemblies}; None counts no carriers.
    """
    rows = []
    for item in summary:
        window = item["position_info"]
        pos = window["position"]
        site = item["insertion_site"]
        seq = pos["seq_ID"]
        inside = item["insertion_location"] == "in gene"
        left, right = window["upstream_position"][-1], window["downstream_position"][0]
        if inside:
            # the region's candidate gene(s): the AUGUSTUS host, or the two neighbours around a RefSeq host
            region_length = pos["end"] - pos["start"]
            site_length = int(site["end"]) - int(site["start"]) + 1
            if region_length > site_length:  # an AUGUSTUS gene hosts the site: the region is that gene
                start, end = pos["start"], pos["end"]
            else:  # only a RefSeq gene hosts it: the two neighbouring genes
                start, end = left["start"], right["end"]
            genes, cds = reference_genes_overlapping(
                annotation_refseq,
                seq,
                min(start, int(site["start"])),
                max(end, int(site["end"]) + 1),
                cds_dict,
            )
            flanking = []
        else:
            genes, cds = [], []
            flanking = reference_genes_overlapping(annotation_refseq, seq, left["start"], right["end"], {})[0]
        n_ref = int(site["reference_assemblies"])
        rows.append(
            {
                "genomic_region": item["region_name"],
                "site": site["site"],
                "seq_ID": seq,
                "seq_length": lengths[seq],
                "site_start": int(site["start"]),
                "site_end": int(site["end"]),
                "location": "in gene" if inside else "between genes",
                "RefSeq_genes": genes,
                "RefSeq_CDS": cds,
                "flanking_genes": flanking,
                "reference_assemblies": n_ref,
                "insertion_assemblies": int(site["insertion_assemblies"]),
                "reference_ratio (%)": n_ref * 100 / genome_num,
                "min_insertion_length": int(float(site["min_length"])),
                "median_insertion_length": float(site["median_length"]),
                "max_insertion_length": int(float(site["max_length"])),
                "ref_group_with_anchors": len(item["up_down_loci"]["ref_up_down_loci"]),
                "divergent_group_with_anchors": len(item["up_down_loci"]["diver_up_down_loci"]),
                "insertion_carriers_with_anchors": len(
                    set(item["up_down_loci"]["diver_up_down_loci"])
                    & set((carriers or {}).get(site["site"], []))
                ),
            }
        )
    return rows


def insertion_statistics(paths, sites_tsv: str) -> None:
    """Histogram of reference assemblies per insertion site, and copies of the insertion result tables.

    Args:
        paths: the insertion ``Paths`` of the run (``Paths.insertion``).
        sites_tsv: the table of all insertion sites.
    """
    os.makedirs(paths.statistics, exist_ok=True)
    counter: Counter = Counter()
    with open(sites_tsv, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            counter[int(row["reference_assemblies"])] += 1
    with open(f"{paths.statistics}/reference_assemblies_per_site_hist.csv", "w") as out:
        out.write("reference_assemblies,sites\n")
        for k in sorted(counter):
            out.write(f"{k},{counter[k]}\n")
    for src in (paths.final_candidates_xlsx, paths.region_genes_csv, paths.refseq_candidates_txt, sites_tsv):
        shutil.copy(src, paths.statistics)
    log.info("Insertion statistics written to %s", paths.statistics)
