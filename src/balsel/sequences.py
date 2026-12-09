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

from . import assembly_annotation
from .augustus import annotate_directory
from .download import header_prefix
from .gff import read_gff, read_gff_augustus
from .log import get_logger

log = get_logger("sequences")

_INDEX_CACHE: dict = {}
# The InterPro protein files live inside the visualization folder (thesis layout); skip that folder.
PROTEIN_DIR_NAME = "protein_extraction"


def _fasta_index(path: str):
    if path not in _INDEX_CACHE:
        _INDEX_CACHE.clear()          # keep one assembly in memory at a time
        _INDEX_CACHE[path] = SeqIO.index(path, "fasta")
    return _INDEX_CACHE[path]


def sequence_label(seq: str, assembly_path: str) -> str:
    """Contig name without the prefix added by ``download.prefix_fasta_headers`` (B2 fix)."""
    prefix = header_prefix(assembly_path)
    if prefix and seq.startswith(prefix):
        return seq[len(prefix):]
    return seq


def extract_sequence(assembly_path: str, accession: str, region_name: str, seq: str, start: int, end: int,
                     orientation: str, output_file: str) -> str | None:
    """Write ``seq:start-end`` (1-based, inclusive) of an assembly to ``output_file``; reverse-complement
    for "reverse". Contig names are matched exactly (B2 fix)."""
    index = _fasta_index(assembly_path)
    if seq not in index:
        log.warning("Warning: Sequence %s not found in %s", seq, accession)
        return None
    target = index[seq].seq[start - 1:end]
    if orientation.lower() == "reverse":
        target = target.reverse_complement()
    name = f"{region_name}__{accession}__{sequence_label(seq, assembly_path)}__{start}-{end}"
    with open(output_file, "w") as fh:
        fh.write(f">{name}\n{target}\n")
    log.debug("Sequence saved to %s", output_file)
    return output_file


def assembly_path_for(assembly_dir: str, accession: str) -> str:
    matches = glob.glob(os.path.join(assembly_dir, f"{accession}*.fna"))
    if not matches:
        raise FileNotFoundError(f"no genome assembly found for {accession} in {assembly_dir}")
    return matches[0]


def random_select(info: dict, number: int, exclude=()) -> dict:
    """Up to ``number`` entries of ``info``, drawn with ``random.sample`` when there are more."""
    candidates = [k for k in info.keys() if k not in exclude]
    if not candidates:
        return {}
    if len(candidates) <= number:
        return info     # thesis behaviour: the excluded entries are not removed in this case
    chosen = random.sample(candidates, number)
    return {k: v for k, v in info.items() if k in chosen}


def extract_group(group_info: dict, region_name: str, label: str, assembly_dir: str, output_path: str,
                  extend: int, number: int, exclude=(), store=None) -> None:
    """Extract the interval between the outermost flank genes (+ ``extend``) for drawn assemblies.
    With ``store`` (an ``assembly_annotation.AnnotationStore``), an assembly that has its own annotation
    gets a GFF3 of that annotation next to the FASTA file, so AUGUSTUS skips it."""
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
        fasta = extract_sequence(path, accession, region_name, seq, start, end, orientation,
                                 os.path.join(out_dir, f"{file_name}.fa"))
        if store is not None and fasta:
            _own_annotation(store, accession, seq, path, fasta, region_name, start, end, orientation, label,
                            output_path)


def _own_annotation(store, accession: str, seq: str, assembly_path: str, fasta: str, region_name: str,
                    start: int, end: int, orientation: str, label: str, output_path: str) -> None:
    """Annotate an extracted region from the assembly's own annotation, if it has one (see
    ``assembly_annotation``); record which annotation the region got."""
    if accession not in store:
        assembly_annotation.record_source(output_path, region_name, accession, label, "AUGUSTUS", "")
        return
    record = next(SeqIO.parse(fasta, "fasta"))
    win_end = start + len(record.seq) - 1                     # the end may lie beyond the contig
    contig = sequence_label(seq, assembly_path)
    reverse = orientation.lower() == "reverse"
    n = assembly_annotation.annotate_extracted(store, accession, contig, fasta, record.id,
                                               str(record.seq), start, win_end, reverse)
    if n:
        assembly_annotation.record_source(output_path, region_name, accession, label, "assembly_annotation", n)
    else:
        log.info("%s %s: no complete annotated gene in %s:%d-%d, AUGUSTUS is used", region_name, accession,
                 contig, start, win_end)
        assembly_annotation.record_source(output_path, region_name, accession, label,
                                          "AUGUSTUS (no annotated gene in region)", "")


def extract_reference_region(summary: list[dict], reference: str, annotation_sorted: dict, output_path: str,
                             extend: int, ref_assembly: str, label: str,
                             transcript_type: str | None = None) -> None:
    """Reference sequence of each region (outermost flank genes +/- ``extend``) and the annotation
    features that lie fully inside it, with coordinates relative to the extracted sequence.
    Features of type ``transcript_type`` are written as "transcript", as the thesis code did for "mRNA":
    "mRNA" for the AUGUSTUS GFF3, ``annotation.type_ref`` for the RefSeq GFF3."""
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
        extract_sequence(ref_assembly, reference, name, seq, start, end, "forward",
                         os.path.join(out_dir, f"{file_name}.fa"))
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
                writer.writerow([seq_name, ann.get("source", "."), ftype, str(ann["start"] - start + 1),
                                 str(ann["end"] - start + 1), ann.get("score", "."), ann.get("strand", "."),
                                 ann.get("phase", "."), ann.get("attributes", ".")])


def extract_visualization_sequences(summary: list[dict], reference: str, gff_refseq: str, gff3_augustus: str,
                                    output_path: str, extend: int, ref_assembly: str, assembly_dir: str,
                                    number: int, augustus_species: str,
                                    augustus_args: list[str] | None = None, type_ref: str = "mRNA",
                                    id_label_ref: str = "locus_tag", augustus_workers: int = 1,
                                    store=None) -> None:
    """Sequences for the clinker plots: up to ``number`` assemblies per allele group, AUGUSTUS on each,
    plus the reference region with its AUGUSTUS and RefSeq annotation."""
    os.makedirs(output_path, exist_ok=True)
    for item in summary:
        name = item["region_name"]
        loci = item["up_down_loci"]
        exclude = [reference]
        extract_group(loci["ref_up_down_loci"], name, "ref_allele", assembly_dir, output_path, extend, number, exclude,
                      store)
        extract_group(loci["diver_up_down_loci"], name, "diver_allele", assembly_dir, output_path, extend, number,
                      exclude, store)
    annotate_directory(output_path, augustus_species, gff3=True, extra_args=augustus_args,
                       workers=augustus_workers)
    extract_reference_region(summary, reference, read_gff_augustus(gff3_augustus), output_path, extend,
                             ref_assembly, "ref_AUGUSTUS", transcript_type="mRNA")
    extract_reference_region(summary, reference, read_gff(gff_refseq, id_label_ref), output_path, extend,
                             ref_assembly, "ref_RefSeq", transcript_type=type_ref)


def extracted_assemblies(sequence_path: str) -> dict:
    """{region: {"ref_allele": [acc, ...], "diver_allele": [...]}} from the .fa file names."""
    result = {}
    for region in sorted(os.listdir(sequence_path)):
        if region == PROTEIN_DIR_NAME or not os.path.isdir(os.path.join(sequence_path, region)):
            continue
        groups = {"ref_allele": [], "diver_allele": []}
        files = [os.path.basename(f) for f in glob.glob(os.path.join(sequence_path, region, "*.fa"))]
        if not files:
            log.warning("Warning: No genome assembly found for %s", region)
        for fname in files:
            parts = fname.strip(".fa").split("__")
            if parts[-1] in groups:
                groups[parts[-1]].append(parts[1])
        result[region] = groups
    return result


def extract_interpro_sequences(output_path: str, summary: list[dict], visualization_path: str, extend: int,
                               assembly_dir: str, number: int, augustus_species: str,
                               augustus_args: list[str] | None = None, augustus_workers: int = 1,
                               store=None) -> None:
    """More assemblies for InterPro: up to ``number`` new ones per group (not drawn before), AUGUSTUS on
    them, then copy everything from the visualization folder."""
    os.makedirs(output_path, exist_ok=True)
    done = extracted_assemblies(visualization_path)
    for item in summary:
        name = item["region_name"]
        loci = item["up_down_loci"]
        extract_group(loci["ref_up_down_loci"], name, "ref_allele", assembly_dir, output_path, extend, number,
                      done[name]["ref_allele"], store)
        extract_group(loci["diver_up_down_loci"], name, "diver_allele", assembly_dir, output_path, extend, number,
                      done[name]["diver_allele"], store)
    annotate_directory(output_path, augustus_species, gff3=True, extra_args=augustus_args,
                       workers=augustus_workers)
    for region in sorted(os.listdir(visualization_path)):
        src = os.path.join(visualization_path, region)
        if region == PROTEIN_DIR_NAME or not os.path.isdir(src):
            continue
        dst = os.path.join(output_path, region)
        os.makedirs(dst, exist_ok=True)
        for path in glob.glob(os.path.join(src, "*")):
            if os.path.isfile(path):
                shutil.copy(path, dst)
