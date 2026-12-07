"""Alignment depth per base, intermediate-depth regions and mean depth per gene.

Ported from legacy ``depth_calculation.py``.
"""
from __future__ import annotations

import os

import pandas as pd

from . import tools
from .log import get_logger

log = get_logger("depth")


def base_depth(bam: str, output_file: str) -> str:
    """``bedtools genomecov -d``: depth at every reference position."""
    tools.require("bedtools")
    os.makedirs(os.path.dirname(output_file), exist_ok=True)
    tools.run(["bedtools", "genomecov", "-ibam", bam, "-d"], stdout_path=output_file)
    log.info("Depth per base written to %s", output_file)
    return output_file


def average_depth(depth_file: str, gff_file: str, output_file: str) -> str:
    """Mean depth over the positions of ``depth_file`` that fall inside each feature of ``gff_file``.
    Writes the GFF columns plus "average_depth" and "included_bases" (positions found)."""
    depth_df = pd.read_csv(depth_file, sep="\t", names=["seqid", "pos", "depth"])
    depth_groups = {seqid: df for seqid, df in depth_df.groupby("seqid")}
    gff_cols = ["seqid", "source", "type", "start", "end", "score", "strand", "phase", "attributes"]
    gff_df = pd.read_csv(gff_file, sep="\t", comment="#", names=gff_cols, dtype={"start": int, "end": int})

    avg_depths, bases = [], []
    for _, row in gff_df.iterrows():
        avg, included = 0, 0
        df = depth_groups.get(row["seqid"])
        if df is not None:
            region = df[(df["pos"] >= row["start"]) & (df["pos"] <= row["end"])]
            included = region["pos"].nunique()
            if included > 0:
                avg = region["depth"].mean()
        avg_depths.append(avg)
        bases.append(included)
    gff_df["average_depth"] = avg_depths
    gff_df["included_bases"] = bases
    gff_df.to_csv(output_file, sep="\t", header=False, index=False)
    log.info("Mean depth per feature written to %s", output_file)
    return output_file


def filter_depth_to_bed(depth_file: str, bed_out: str, lower: float, upper: float) -> str:
    """Positions with lower <= depth <= upper, as 1-bp BED intervals."""
    with open(depth_file) as infile, open(bed_out, "w") as outfile:
        for line in infile:
            chrom, pos, depth = line.strip().split("\t")
            pos = int(pos)
            if lower <= float(depth) <= upper:
                outfile.write(f"{chrom}\t{pos - 1}\t{pos}\n")
    return bed_out


def merge_positions(bed_in: str, bed_out: str, distance: int) -> str:
    tools.require("bedtools")
    tools.run(["bedtools", "merge", "-d", str(distance), "-i", bed_in], stdout_path=bed_out)
    return bed_out


def filter_region_length(bed_in: str, bed_out: str, min_length: int) -> str:
    """Keep merged regions with end - start - 1 > ``min_length`` (the thesis definition of length;
    one less than the BED length)."""
    with open(bed_in) as infile, open(bed_out, "w") as outfile:
        for line in infile:
            cols = line.strip().split()
            if len(cols) < 3:
                continue
            seqid, start, end = cols[0], int(cols[1]), int(cols[2])
            length = end - start - 1
            if length > min_length:
                outfile.write(f"{seqid}\t{start}\t{end}\t{length}\n")
    return bed_out


def filter_positions_in_regions(depth_file: str, region_bed: str, output_file: str) -> str:
    """Lines of ``depth_file`` whose position lies inside one of the BED regions."""
    regions: dict[str, list[tuple[int, int]]] = {}
    with open(region_bed) as fh:
        for line in fh:
            cols = line.strip().split()
            if len(cols) < 3:
                continue
            regions.setdefault(cols[0], []).append((int(cols[1]), int(cols[2])))
    for seqid in regions:
        regions[seqid].sort()
    with open(depth_file) as infile, open(output_file, "w") as out:
        for line in infile:
            seqid, pos, _ = line.split()
            pos = int(pos)
            for start, end in regions.get(seqid, ()):
                if start < pos <= end:
                    out.write(line)
                    break
    return output_file


def intermediate_depth_positions(tmp_dir: str, lower: float, upper: float, distance: int,
                                 min_length: int) -> str:
    """Positions of the per-base depth file that lie in merged intermediate-depth regions."""
    base = f"{tmp_dir}/single_nucleotides_depth.txt"
    filtered_bed = f"{tmp_dir}/filtered_nucleotides.bed"
    merged_bed = f"{tmp_dir}/merged_genomic_region.bed"
    regions_bed = f"{tmp_dir}/filtered_genomic_region.bed"
    positions = f"{tmp_dir}/filtered_region_nucleotides.txt"
    filter_depth_to_bed(base, filtered_bed, lower, upper)
    merge_positions(filtered_bed, merged_bed, distance)
    filter_region_length(merged_bed, regions_bed, min_length)
    filter_positions_in_regions(base, regions_bed, positions)
    log.info("Intermediate-depth regions: %s", regions_bed)
    return positions


def calculate_depth_all(gene_depth: str, region_depth: str, bam: str, tmp_dir: str, gff_file: str,
                        lower: float, upper: float, distance: int, min_length: int) -> None:
    """Depth per base, mean depth per gene, and mean depth per gene over intermediate-depth regions."""
    base = base_depth(bam, f"{tmp_dir}/single_nucleotides_depth.txt")
    average_depth(base, gff_file, gene_depth)
    positions = intermediate_depth_positions(tmp_dir, lower, upper, distance, min_length)
    average_depth(positions, gff_file, region_depth)
