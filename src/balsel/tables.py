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


def region_genes(summary: list[dict], annotation_refseq: dict, annotation_augustus: dict, region_csv: str,
                 refseq_txt: str) -> list[list]:
    """CSV of RefSeq and AUGUSTUS genes per candidate region, and the list of all RefSeq genes (for GO).

    A gene is listed when its start or its end lies inside the region (thesis rule, see P2-R4)."""
    os.makedirs(os.path.dirname(region_csv), exist_ok=True)
    os.makedirs(os.path.dirname(refseq_txt), exist_ok=True)
    rows, all_refseq = [], []
    for item in summary:
        name = item["region_name"]
        pos = item["position_info"]["position"]
        seq, r_start, r_end = pos["seq_ID"], pos["start"], pos["end"]

        def inside(feature):
            return r_start <= feature["start"] <= r_end or r_start <= feature["end"] <= r_end

        refseq = []
        for feature in annotation_refseq[seq]:
            if inside(feature):
                refseq.append(feature["id"])
                all_refseq.extend(refseq)   # thesis code; duplicates are removed below
        augustus = [f["id"] for f in annotation_augustus[seq] if inside(f)]
        rows.append([name, seq, r_start, r_end, "|".join(refseq), len(refseq), "|".join(augustus), len(augustus)])

    with open(region_csv, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(["genomic_region", "region_seq", "region_start", "region_end", "RefSeq_genes",
                         "RefSeq_gene_num", "Augustus_genes", "Augustus_gene_num"])
        writer.writerows(rows)
    with open(refseq_txt, "w", newline="", encoding="utf-8") as fh:
        for gene in list(set(all_refseq)):   # set order: PYTHONHASHSEED is fixed to 0 by the CLI
            fh.write(f"{gene}\n")
    log.info("Genes per region: %s; RefSeq candidate genes: %s", region_csv, refseq_txt)
    return rows


def reference_genes_overlapping(annotation_sorted: dict, seq: str, start: int, end: int, cds_dict: dict):
    """RefSeq genes (and their protein IDs) that overlap ``seq:start-end``."""
    genes, cds = [], []
    for feature in annotation_sorted[seq]:
        if end < feature["start"] or feature["end"] < start:
            continue
        genes.append(feature["id"])
        if not cds_dict:
            continue
        cds.append(cds_dict.get(feature["id"], "not_found"))
    return genes, cds


def chromosome_lengths(fai: str) -> dict:
    lengths = {}
    with open(fai) as fh:
        for line in fh:
            fields = line.rstrip().split("\t")
            lengths[fields[0]] = int(fields[1])
    return lengths


def final_candidates(summary: list[dict], candidate_data: list[dict], genome_num: int, annotation_refseq: dict,
                     cds_dict: dict, lengths: dict) -> list[dict]:
    """One row per candidate gene (AUGUSTUS) inside a kept region."""
    rows = []
    for item in summary:
        pos = item["position_info"]["position"]
        seq, r_start, r_end = pos["seq_ID"], pos["start"], pos["end"]
        for row in candidate_data:
            if row["seq_ID"] != seq:
                continue
            if not (r_start <= row["start"] <= r_end or r_start <= row["end"] <= r_end):
                continue
            genes, cds = reference_genes_overlapping(annotation_refseq, row["seq_ID"], row["start"], row["end"],
                                                     cds_dict)
            rows.append({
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
            })
    return rows


def save_final_candidates(rows: list[dict], output_file: str) -> str:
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
    header = ["seqid", "source", "feature", "start", "end", "score", "strand", "phase", "id", "mean_depth",
              "covered_bases"]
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


def statistics(paths, genome_num: int) -> None:
    """Files for the thesis figures, in ``statistics_data/``."""
    os.makedirs(paths.statistics, exist_ok=True)
    depth_histogram(paths.base_depth, f"{paths.statistics}/depth_hist.csv", genome_num)
    depth_table_to_csv(paths.region_depth, f"{paths.statistics}/filtered_gene_depth.csv", genome_num)
    depth_table_to_csv(paths.gene_depth, f"{paths.statistics}/all_gene_depth.csv", genome_num)
    for src in (paths.final_candidates_xlsx, paths.region_genes_csv, paths.refseq_candidates_txt):
        shutil.copy(src, paths.statistics)
    log.info("Statistics files written to %s", paths.statistics)
