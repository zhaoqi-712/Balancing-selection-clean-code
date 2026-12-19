"""Extract the candidate region (plus flanks) from the assemblies and the reference, for clinker and
InterPro. Ported from legacy ``make_outputs.py``.
"""

from __future__ import annotations

import csv
import glob
import os
import random
import shutil

from Bio import SeqIO

from .augustus import annotate_directory
from .download import header_prefix
from .gff import read_gff, read_gff_augustus
from .log import get_logger

log = get_logger("sequences")

_INDEX_CACHE: dict = {}
# The InterPro protein files live inside the visualization folder (thesis layout); skip that folder.
PROTEIN_DIR_NAME = "protein_extraction"


def _fasta_index(path: str):
    """Indexed FASTA file; only the last one asked for is kept open.

    Args:
        path: the FASTA file.
    """
    if path not in _INDEX_CACHE:
        for index in _INDEX_CACHE.values():  # keep one assembly open at a time
            index.close()
        _INDEX_CACHE.clear()
        _INDEX_CACHE[path] = SeqIO.index(path, "fasta")
    return _INDEX_CACHE[path]


def sequence_label(seq: str, assembly_path: str) -> str:
    """Contig name without the prefix added by ``download.prefix_fasta_headers`` (B2 fix).

    Args:
        seq: contig name as in the BAM file.
        assembly_path: the assembly FASTA the contig comes from.
    """
    prefix = header_prefix(assembly_path)
    if prefix and seq.startswith(prefix):
        return seq[len(prefix) :]
    return seq


def extract_sequence(
    assembly_path: str,
    accession: str,
    region_name: str,
    seq: str,
    start: int,
    end: int,
    orientation: str,
    output_file: str,
) -> str | None:
    """Write ``seq:start-end`` of an assembly to a FASTA file; reverse-complement for "reverse".

    Contig names are matched exactly (B2 fix). The record is named
    ``<region>__<accession>__<contig>__<start>-<end>``.

    Args:
        assembly_path: the assembly FASTA.
        accession: accession of the assembly.
        region_name: name of the region, for the record name.
        seq: contig name.
        start: start on the contig (1-based, inclusive).
        end: end on the contig (1-based, inclusive).
        orientation: "forward" or "reverse".
        output_file: output FASTA file.

    Returns:
        ``output_file``, or None when the contig is not in the assembly.
    """
    index = _fasta_index(assembly_path)
    if seq not in index:
        log.warning("Sequence %s not found in %s", seq, accession)
        return None
    target = index[seq].seq[start - 1 : end]
    if orientation.lower() == "reverse":
        target = target.reverse_complement()
    name = f"{region_name}__{accession}__{sequence_label(seq, assembly_path)}__{start}-{end}"
    with open(output_file, "w") as fh:
        fh.write(f">{name}\n{target}\n")
    log.debug("Sequence saved to %s", output_file)
    return output_file


def assembly_path_for(assembly_dir: str, accession: str) -> str:
    """FASTA file of an assembly: ``<accession>_*.fna`` in the assembly folder (the first one if there are several).

    Args:
        assembly_dir: folder with the assembly FASTA files.
        accession: the accession.

    Raises:
        FileNotFoundError: no file matches.
    """
    matches = sorted(glob.glob(os.path.join(glob.escape(assembly_dir), f"{glob.escape(accession)}_*.fna")))
    if not matches:
        raise FileNotFoundError(f"no genome assembly found for {accession} in {assembly_dir}")
    if len(matches) > 1:
        log.warning("Several assembly files for %s, using %s", accession, os.path.basename(matches[0]))
    return matches[0]


def random_select(info: dict, number: int, exclude=()) -> dict:
    """Up to ``number`` entries of a dict, drawn with ``random.sample`` when there are more.

    Thesis behaviour: when there are no more candidates than ``number``, the whole dict is returned, including
    the excluded entries.

    Args:
        info: {accession: anchors} of one allele group.
        number: how many to draw.
        exclude: accessions that are not drawn.
    """
    candidates = [k for k in info if k not in exclude]
    if not candidates:
        return {}
    if len(candidates) <= number:
        return info  # thesis behaviour: the excluded entries are not removed in this case
    chosen = random.sample(candidates, number)
    return {k: v for k, v in info.items() if k in chosen}


def extract_group(
    group_info: dict,
    region_name: str,
    label: str,
    assembly_dir: str,
    output_path: str,
    extend: int,
    number: int,
    exclude=(),
) -> None:
    """Extract the region of drawn assemblies of one allele group: between the outermost flank genes, + ``extend``.

    Args:
        group_info: {accession: anchors} of the group (``positions.group_loci``).
        region_name: name of the region; the files go to ``<output_path>/<region_name>/``.
        label: "ref_allele" or "diver_allele", the last part of the file names.
        assembly_dir: folder with the assembly FASTA files.
        output_path: output folder.
        extend: bp added on both sides.
        number: assemblies drawn (``random_select``).
        exclude: accessions that are not drawn.
    """
    for accession, info in random_select(group_info, number, exclude).items():
        seq = list(info["seq_chromosome"])[0]
        up = info["upstream_read_position"][seq]
        down = info["downstream_read_position"][seq]
        start = max(1, min(up["start"], down["start"]) - extend)
        end = max(up["end"], down["end"]) + extend
        orientation = up["orientation"]
        path = assembly_path_for(assembly_dir, accession)
        out_dir = os.path.join(output_path, region_name)
        os.makedirs(out_dir, exist_ok=True)
        file_name = f"{region_name}__{accession}__{sequence_label(seq, path)}__{start}-{end}__{label}"
        extract_sequence(
            path,
            accession,
            region_name,
            seq,
            start,
            end,
            orientation,
            os.path.join(out_dir, f"{file_name}.fa"),
        )


def extract_reference_region(
    summary: list[dict],
    reference: str,
    annotation_sorted: dict,
    output_path: str,
    extend: int,
    ref_assembly: str,
    label: str,
    transcript_type: str | None = None,
) -> None:
    """Reference sequence of each region and the annotation features that lie fully inside it.

    The sequence runs from the outermost flank genes +/- ``extend``; feature coordinates are written relative
    to the extracted sequence. Features of type ``transcript_type`` are written as "transcript", as the thesis
    code did for "mRNA".

    Args:
        summary: the kept regions.
        reference: reference name, for the file and record names.
        annotation_sorted: {seq_ID: [feature, ...]} sorted (AUGUSTUS GFF3 or RefSeq GFF).
        output_path: output folder, one subfolder per region.
        extend: bp added on both sides.
        ref_assembly: reference genome FASTA.
        label: last part of the file names, e.g. "ref_AUGUSTUS".
        transcript_type: feature type written as "transcript": "mRNA" for the AUGUSTUS GFF3,
            ``annotation.type_ref`` for the RefSeq GFF3; None renames nothing.
    """
    for item in summary:
        name = item["region_name"]
        window = item["position_info"]
        seq = window["position"]["seq_ID"]
        start = max(1, window["upstream_position"][0]["start"] - extend)
        features = annotation_sorted[seq]
        end = min(window["downstream_position"][-1]["end"] + extend, features[-1]["end"])
        out_dir = os.path.join(output_path, name)
        os.makedirs(out_dir, exist_ok=True)
        file_name = f"{name}__{reference}__{seq}__{start}-{end}__{label}"
        extract_sequence(
            ref_assembly,
            reference,
            name,
            seq,
            start,
            end,
            "forward",
            os.path.join(out_dir, f"{file_name}.fa"),
        )
        seq_name = f"{name}__{reference}__{seq}__{start}-{end}"
        with open(os.path.join(out_dir, f"{file_name}.gff3"), "w", encoding="utf-8", newline="") as out:
            out.write(f"##gff-version 3 {file_name}\n")
            writer = csv.writer(out, delimiter="\t", lineterminator="\n")
            for ann in features:
                if not (ann["start"] >= start and ann["end"] <= end):
                    continue
                ftype = ann.get("type", ".")
                if transcript_type and ftype == transcript_type:
                    ftype = "transcript"
                writer.writerow(
                    [
                        seq_name,
                        ann.get("source", "."),
                        ftype,
                        str(ann["start"] - start + 1),
                        str(ann["end"] - start + 1),
                        ann.get("score", "."),
                        ann.get("strand", "."),
                        ann.get("phase", "."),
                        ann.get("attributes", "."),
                    ]
                )


def extract_visualization_sequences(
    summary: list[dict],
    reference: str,
    gff_refseq: str,
    gff3_augustus: str,
    output_path: str,
    extend: int,
    ref_assembly: str,
    assembly_dir: str,
    number: int,
    augustus_species: str,
    augustus_args: list[str] | None = None,
    type_ref: str = "mRNA",
    id_label_ref: str = "locus_tag",
    augustus_workers: int = 1,
) -> None:
    """Sequences for the clinker plots: drawn assemblies of both groups with AUGUSTUS, and the reference region.

    Args:
        summary: the kept regions.
        reference: reference name (also excluded from the draws).
        gff_refseq: RefSeq GFF of the reference.
        gff3_augustus: AUGUSTUS GFF3 of the reference.
        output_path: output folder, one subfolder per region.
        extend: bp added on both sides (``extraction.extend``).
        ref_assembly: reference genome FASTA.
        assembly_dir: folder with the assembly FASTA files.
        number: assemblies drawn per group (``extraction.assemblies_visualization``).
        augustus_species: AUGUSTUS species name.
        augustus_args: extra AUGUSTUS options.
        type_ref: RefSeq feature type written as "transcript" (``annotation.type_ref``).
        id_label_ref: attribute with the RefSeq gene ID (``annotation.id_label_ref``).
        augustus_workers: AUGUSTUS runs at the same time.
    """
    os.makedirs(output_path, exist_ok=True)
    for item in summary:
        name = item["region_name"]
        loci = item["up_down_loci"]
        exclude = [reference]
        extract_group(
            loci["ref_up_down_loci"], name, "ref_allele", assembly_dir, output_path, extend, number, exclude
        )
        extract_group(
            loci["diver_up_down_loci"],
            name,
            "diver_allele",
            assembly_dir,
            output_path,
            extend,
            number,
            exclude,
        )
    annotate_directory(
        output_path, augustus_species, gff3=True, extra_args=augustus_args, workers=augustus_workers
    )
    extract_reference_region(
        summary,
        reference,
        read_gff_augustus(gff3_augustus),
        output_path,
        extend,
        ref_assembly,
        "ref_AUGUSTUS",
        transcript_type="mRNA",
    )
    extract_reference_region(
        summary,
        reference,
        read_gff(gff_refseq, id_label_ref),
        output_path,
        extend,
        ref_assembly,
        "ref_RefSeq",
        transcript_type=type_ref,
    )


def extracted_assemblies(sequence_path: str) -> dict:
    """Assemblies already extracted per region and group, read from the .fa file names.

    Args:
        sequence_path: folder with one subfolder per region.

    Returns:
        {region: {"ref_allele": [accession, ...], "diver_allele": [...]}}.
    """
    result = {}
    for region in sorted(os.listdir(sequence_path)):
        if region == PROTEIN_DIR_NAME or not os.path.isdir(os.path.join(sequence_path, region)):
            continue
        groups = {"ref_allele": [], "diver_allele": []}
        files = [os.path.basename(f) for f in glob.glob(os.path.join(sequence_path, region, "*.fa"))]
        if not files:
            log.warning("No genome assembly found for %s", region)
        for fname in files:
            parts = fname.removesuffix(".fa").split("__")
            if parts[-1] in groups:
                groups[parts[-1]].append(parts[1])
        result[region] = groups
    return result


def extract_interpro_sequences(
    output_path: str,
    summary: list[dict],
    visualization_path: str,
    extend: int,
    assembly_dir: str,
    number: int,
    augustus_species: str,
    augustus_args: list[str] | None = None,
    augustus_workers: int = 1,
) -> None:
    """More assemblies for InterPro: up to ``number`` new ones per group, AUGUSTUS on them, plus the plot sequences.

    Assemblies drawn for the plots are not drawn again; all files of the visualization folder are copied in.

    Args:
        output_path: output folder, one subfolder per region.
        summary: the kept regions.
        visualization_path: folder of the clinker-plot sequences (step "sequences").
        extend: bp added on both sides.
        assembly_dir: folder with the assembly FASTA files.
        number: new assemblies drawn per group.
        augustus_species: AUGUSTUS species name.
        augustus_args: extra AUGUSTUS options.
        augustus_workers: AUGUSTUS runs at the same time.
    """
    os.makedirs(output_path, exist_ok=True)
    done = extracted_assemblies(visualization_path)
    for item in summary:
        name = item["region_name"]
        loci = item["up_down_loci"]
        extract_group(
            loci["ref_up_down_loci"],
            name,
            "ref_allele",
            assembly_dir,
            output_path,
            extend,
            number,
            done[name]["ref_allele"],
        )
        extract_group(
            loci["diver_up_down_loci"],
            name,
            "diver_allele",
            assembly_dir,
            output_path,
            extend,
            number,
            done[name]["diver_allele"],
        )
    annotate_directory(
        output_path, augustus_species, gff3=True, extra_args=augustus_args, workers=augustus_workers
    )
    for region in sorted(os.listdir(visualization_path)):
        src = os.path.join(visualization_path, region)
        if region == PROTEIN_DIR_NAME or not os.path.isdir(src):
            continue
        dst = os.path.join(output_path, region)
        os.makedirs(dst, exist_ok=True)
        for path in glob.glob(os.path.join(src, "*")):
            if os.path.isfile(path):
                shutil.copy(path, dst)
