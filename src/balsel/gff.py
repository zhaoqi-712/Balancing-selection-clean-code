"""Read GFF annotations (RefSeq and AUGUSTUS) and build ID tables.

Ported from legacy ``load_reference.py`` and ``prepare_alignment.extract_annotations``.
"""

from __future__ import annotations

import csv
from collections import defaultdict

from .log import get_logger

log = get_logger("gff")

GFF_COLUMNS = ["seq_ID", "source", "type", "start", "end", "score", "strand", "phase", "attributes"]


class AnnotationError(ValueError):
    """An annotation setting matches nothing in the GFF file."""


def extract_annotations(
    gff_in: str, gff_out: str, feature_type: str, key_words=None, setting: str = "feature type"
) -> str:
    """Write the lines of ``gff_in`` whose 3rd column is ``feature_type`` (and that contain every word
    in ``key_words``, if given) to ``gff_out``. Raises AnnotationError when no line matches; ``setting``
    names the configuration key in the message.
    """
    count = 0
    with open(gff_in) as infile, open(gff_out, "w") as outfile:
        for line in infile:
            if line.startswith("#") or not line.strip():
                continue
            columns = line.strip().split("\t")
            if len(columns) >= 3 and columns[2] == feature_type:
                if key_words and not all(kw in line for kw in key_words):
                    continue
                outfile.write(line)
                count += 1
    log.info("Extracted %d %s entries to %s", count, feature_type, gff_out)
    if count == 0:
        types = ", ".join(sorted(count_gff_features(gff_in, log_counts=False)))
        extra = f" containing all of {key_words} (annotation.key_words)" if key_words else ""
        raise AnnotationError(
            f"{gff_in}: no '{feature_type}' features{extra}; check {setting}. "
            f"Feature types in the file: {types or 'none'}"
        )
    return gff_out


def require_attribute(gff_path: str, attribute: str, setting: str) -> int:
    """Number of features in ``gff_path`` that carry ``attribute``. Raises AnnotationError when none
    does (a typo in ``setting`` would otherwise give every gene the ID ".").
    """
    found = total = 0
    with open(gff_path, encoding="utf-8-sig") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            columns = line.rstrip("\n").split("\t")
            if len(columns) < 9:
                continue
            total += 1
            keys = {a.split("=", 1)[0].strip() for a in columns[8].split(";") if "=" in a}
            if attribute in keys:
                found += 1
    if found == 0:
        raise AnnotationError(
            f"{gff_path}: none of the {total} features has a '{attribute}' attribute; check {setting}"
        )
    return found


def count_gff_features(gff_file: str, log_counts: bool = True) -> dict:
    counts: dict[str, int] = {}
    with open(gff_file, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            columns = line.strip().split("\t")
            if len(columns) < 3:
                continue
            counts[columns[2]] = counts.get(columns[2], 0) + 1
    if log_counts:
        for feature, count in counts.items():
            log.info("GFF feature %s: %d", feature, count)
    return counts


def annotation_rank(annotation_sorted: dict) -> dict:
    """Number the features of each sequence 1, 2, ... in start order (field "rank")."""
    for features in annotation_sorted.values():
        for i, feature in enumerate(features, start=1):
            feature["rank"] = i
    return annotation_sorted


def read_gff(gff_path: str, id_label: str = "locus_tag", keep_type: str | None = None) -> dict:
    """Read a GFF3 file into {seq_ID: [feature, ...]} sorted by start; "id" is the ``id_label``
    attribute.
    """
    gff_dict = defaultdict(list)
    with open(gff_path, encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh, delimiter="\t", fieldnames=GFF_COLUMNS)
        for row in reader:
            if row["seq_ID"].startswith("#"):
                continue
            if keep_type and row["type"] != keep_type:
                continue
            for attr in row["attributes"].split(";"):
                if attr.strip() == "":
                    continue
                if "=" in attr:
                    key, value = attr.strip().split("=", 1)
                    row[key] = value
            row_data = {}
            for key, value in row.items():
                if key == "attributes":
                    continue
                if key in ("start", "end"):
                    row_data[key] = int(value)
                    continue
                row_data[key] = value
            row_data["attributes"] = row["attributes"]
            row_data["id"] = row_data.get(id_label, ".")
            gff_dict[row["seq_ID"]].append(row_data)
    for seq in gff_dict:
        gff_dict[seq].sort(key=lambda x: x["start"])
    # Only meaningful for a selected feature type (region and sequence_feature lines have no locus_tag)
    missing = sum(1 for features in gff_dict.values() for f in features if f["id"] == ".") if keep_type else 0
    if missing:
        log.warning(
            "%s: %d %s features have no %s attribute (check annotation.id_label_ref)",
            gff_path,
            missing,
            keep_type,
            id_label,
        )
    return annotation_rank(dict(gff_dict))


def read_gff_augustus(gff_path: str, keep_type: str | None = None) -> dict:
    """Read an AUGUSTUS GFF file. AUGUSTUS writes a single ID in the attribute column, which is used
    as "id".
    """
    gff_dict = defaultdict(list)
    with open(gff_path, encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh, delimiter="\t", fieldnames=GFF_COLUMNS)
        for row in reader:
            if row["seq_ID"].startswith("#"):
                continue
            if keep_type and row["type"] != keep_type:
                continue
            row_data = {"id": row["attributes"]}
            for key, value in row.items():
                if key in ("start", "end"):
                    row_data[key] = int(value)
                    continue
                row_data[key] = value
            gff_dict[row["seq_ID"]].append(row_data)
    for seq in gff_dict:
        gff_dict[seq].sort(key=lambda x: x["start"])
    return annotation_rank(dict(gff_dict))


def annotation_by_id(annotation_sorted: dict) -> dict:
    """{seq_ID: [feature, ...]} -> {seq_ID: {id: feature}}"""
    return {seq: {a["id"]: a for a in features} for seq, features in annotation_sorted.items()}


def load_annotation_refseq(gff_path: str, id_label: str, feature_type: str):
    annotation_sorted = read_gff(gff_path, id_label, feature_type)
    return annotation_sorted, annotation_by_id(annotation_sorted)


def load_annotation_augustus(gff_path: str, feature_type: str):
    annotation_sorted = read_gff_augustus(gff_path, feature_type)
    return annotation_sorted, annotation_by_id(annotation_sorted)


def create_id_table(
    gff_path: str,
    output_csv: str,
    id_label: str = "locus_tag",
    keep_type: str = "CDS",
    protein_label: str = "protein_id",
) -> str:
    """CSV with protein_id (attribute ``protein_label``), gene_id (``id_label``) and mrna_id (the CDS
    Parent, without NCBI's "rna-" prefix) for every CDS of the reference GFF.
    """
    rows = []
    for features in read_gff(gff_path, id_label, keep_type).values():
        for feature in features:
            protein_id = feature.get(protein_label)
            gene_id = feature.get(id_label)
            if protein_id is None or gene_id is None:
                continue
            parent = feature.get("Parent", "")
            mrna_id = parent[4:].split("-")[-1] if parent.startswith("rna-") else parent  # NCBI: rna-XM_...
            rows.append([protein_id, gene_id, mrna_id])
    if not rows:
        raise AnnotationError(
            f"{gff_path}: no {keep_type} feature has both '{protein_label}' "
            f"(annotation.protein_id_label) and '{id_label}' (annotation.id_label_ref)"
        )
    with open(output_csv, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(["protein_id", "gene_id", "mrna_id"])
        writer.writerows(rows)
    return output_csv


def csv_to_dict(path: str, key_header: str, value_header: str) -> dict:
    result = {}
    with open(path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            result[row[key_header]] = row[value_header] or "not_found"
    return result
