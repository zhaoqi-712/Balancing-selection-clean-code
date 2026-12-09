"""Use the assemblies' own gene annotations instead of AUGUSTUS (setting ``assembly_annotation``).

Position in the pipeline: steps ``sequences`` and ``interpro_sequences``. Without this setting every
extracted assembly region is annotated with AUGUSTUS. With ``assembly_annotation.enabled: true``, an
assembly that has its own annotation (GFF3 or GTF, e.g. from NCBI, funannotate or BRAKER) gets the genes
of that annotation instead; assemblies without one still go to AUGUSTUS.

How the annotation is used
--------------------------
For every extracted region the genes whose coding sequence lies fully inside the region are taken from
the assembly's annotation, moved to region coordinates (and mirrored when the region was
reverse-complemented), and written as a GFF3 file shaped like AUGUSTUS output, next to the region's
FASTA file:

* one transcript per gene (the one with the longest CDS), as ``gene`` / ``mRNA`` / ``CDS`` lines with IDs
  ``<label>``, ``<label>.t1`` and ``<label>.t1.cds``. clinker joins the CDS parts of a gene by ID and names
  the gene after it, so every gene is one arrow named ``<label>.t1.cds``, as AUGUSTUS genes are
  (``g1.t1.cds``);
* ``# start gene <label>`` ... ``# protein sequence = [...]`` ... ``# end gene <label>`` comments with the
  translated CDS, which the InterPro step reads as it reads AUGUSTUS output.

``<label>`` is the gene's own name (locus_tag, else gene ID or Name, without NCBI's ``gene-`` prefix) with
characters that the later steps use as separators (``.``, ``__``, spaces, ``;``, ``=``, ``,``) replaced by
``_``. The original ID is kept in the ``original_id`` attribute (and ``product`` when present).

AUGUSTUS skips a FASTA file whose GFF3 output already exists, so the regions written here are not
predicted again. A region in which the annotation has no complete gene (for example a contig the
annotation does not cover) is left to AUGUSTUS. Every decision is listed in
``annotation_sources.tsv`` in the sequence folder.

The annotation files are parsed once per run into ``<main>/assembly_annotations/<assembly>.pickle``
(genes by contig), so each region reads only the small cached file.
"""
from __future__ import annotations

import csv
import glob
import gzip
import hashlib
import os
import pickle
import re
from collections import defaultdict
from dataclasses import dataclass, field
from urllib.parse import unquote

from Bio.Seq import Seq

from .log import get_logger

log = get_logger("assembly_annotation")

ANNOTATION_EXTENSIONS = (".gff3", ".gff", ".gtf")
SOURCES_TABLE = "annotation_sources.tsv"
CACHE_VERSION = 1


# ==== 1. Which assembly has which annotation file ===================================================

def _is_annotation_file(name: str) -> bool:
    base = name[:-3] if name.endswith(".gz") else name
    return base.lower().endswith(ANNOTATION_EXTENSIONS)


def _strip_fasta_ext(name: str) -> str:
    base = name[:-3] if name.endswith(".gz") else name
    return os.path.splitext(base)[0]


def read_table(path: str) -> list[tuple[str, str]]:
    """Rows (assembly, annotation file) of the mapping table. Tab- or comma-separated, two columns; lines
    starting with "#", empty lines and a header row ("assembly", ...) are skipped."""
    rows = []
    with open(path, encoding="utf-8-sig") as fh:
        for n, line in enumerate(fh, 1):
            if not line.strip() or line.startswith("#"):
                continue
            parts = [p.strip() for p in (line.rstrip("\n").split("\t") if "\t" in line else line.split(","))]
            parts = [p for p in parts if p]
            if len(parts) < 2:
                raise ValueError(f"{path}, line {n}: need two columns, assembly and annotation file")
            if not rows and parts[0].lower() in ("assembly", "assembly_id", "accession", "genome"):
                continue
            rows.append((parts[0], parts[1]))
    return rows


def resolve(cfg_section: dict, assemblies: list[str], local_files: dict[str, str] | None = None
            ) -> dict[str, str]:
    """{assembly ID: annotation file} for the assemblies of the run.

    ``cfg_section`` is the ``assembly_annotation`` setting. With a ``table``, its first column names the
    assembly by its accession (or, for local assemblies, by the run ID ``LOC_000001.1``, the FASTA file name
    or the file name without extension); the second column is a path, relative to ``folder`` when that is
    set (else to the table's folder). Without a table every annotation file in ``folder`` is matched by name:
    a file whose name starts with the accession (``GCA_000002655.1.gff3``,
    ``GCA_000002655.1_ASM265v1_genomic.gff.gz``) or, for local assemblies, with the FASTA file name without
    extension. ``local_files`` is {run ID: original FASTA file name} for local assemblies.
    Raises ValueError for a table row that names an unknown assembly or a missing file."""
    local_files = local_files or {}
    aliases: dict[str, str] = {a: a for a in assemblies}
    for acc, fname in local_files.items():
        aliases.setdefault(os.path.basename(fname), acc)
        aliases.setdefault(_strip_fasta_ext(os.path.basename(fname)), acc)
    folder = cfg_section.get("folder")
    table = cfg_section.get("table")
    result: dict[str, str] = {}
    if table:
        base = folder or os.path.dirname(table)
        for name, path in read_table(table):
            if name not in aliases:
                raise ValueError(f"assembly_annotation.table: '{name}' is not an assembly of this run")
            full = path if os.path.isabs(path) else os.path.join(base, path)
            if not os.path.isfile(full):
                raise ValueError(f"assembly_annotation.table: file not found for {name}: {full}")
            acc = aliases[name]
            if acc in result and result[acc] != full:
                raise ValueError(f"assembly_annotation.table: two files for {name}")
            result[acc] = os.path.abspath(full)
        return result
    files = sorted(f for f in os.listdir(folder) if _is_annotation_file(f)
                   and os.path.isfile(os.path.join(folder, f)))
    keys = sorted(aliases, key=len, reverse=True)       # longest name first: GCA_1.1 vs GCA_1.10
    for fname in files:
        for key in keys:
            if fname.startswith(key) and (len(fname) == len(key) or not fname[len(key)].isalnum()):
                acc = aliases[key]
                if acc in result:
                    raise ValueError(f"assembly_annotation.folder: two annotation files for {acc}: "
                                     f"{os.path.basename(result[acc])}, {fname}; use a table")
                result[acc] = os.path.abspath(os.path.join(folder, fname))
                break
    return result


def fingerprint_data(mapping: dict[str, str]) -> list:
    """What the resume fingerprint records about the annotation files: name and size."""
    return [(acc, os.path.basename(p), os.path.getsize(p)) for acc, p in sorted(mapping.items())]


# ==== 2. Parse GFF3 / GTF into gene models ===========================================================

@dataclass
class Gene:
    label: str
    original_id: str
    seq: str
    strand: str
    start: int
    end: int
    cds: list[tuple[int, int, int]] = field(default_factory=list)   # (start, end, phase), genomic order
    product: str = ""


def _open(path: str):
    return gzip.open(path, "rt", encoding="utf-8", errors="replace") if path.endswith(".gz") \
        else open(path, encoding="utf-8-sig", errors="replace")


def _gff3_attrs(text: str) -> dict:
    attrs = {}
    for part in text.strip().strip(";").split(";"):
        if "=" in part:
            key, value = part.split("=", 1)
            attrs[key.strip()] = unquote(value.strip())
    return attrs


_GTF_ATTR = re.compile(r'\s*([^\s;]+)\s+"?([^";]*)"?\s*;?')


def _gtf_attrs(text: str) -> dict:
    return {m.group(1): m.group(2) for m in _GTF_ATTR.finditer(text)}


def _clean_label(text: str) -> str:
    text = re.sub(r"^(gene|rna|cds)[-:]", "", text)
    text = re.sub(r"[.\s;=,/|]+", "_", text)
    text = re.sub(r"_{2,}", "_", text).strip("_")
    return text or "gene"


def parse_annotation(path: str) -> dict[str, list[Gene]]:
    """{contig: [Gene, ...] sorted by start} from a GFF3 or GTF file (plain or .gz).

    Gene models are built from the CDS lines: GFF3 CDS -> Parent transcript -> Parent gene (a CDS whose
    Parent is the gene itself, or that has no Parent, also works); GTF CDS -> transcript_id / gene_id. Of
    several transcripts of a gene the one with the longest CDS is kept."""
    features: dict[str, dict] = {}            # GFF3 ID -> {type, parent, attrs}
    cds_by_tx: dict[tuple, list] = defaultdict(list)
    tx_info: dict[tuple, dict] = {}
    is_gtf = None
    with _open(path) as fh:
        for line in fh:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9:
                continue
            if is_gtf is None:
                is_gtf = "=" not in cols[8] and '"' in cols[8]
            seq, ftype, start, end, strand, phase = cols[0], cols[2], int(cols[3]), int(cols[4]), cols[6], cols[7]
            attrs = _gtf_attrs(cols[8]) if is_gtf else _gff3_attrs(cols[8])
            if is_gtf:
                if ftype != "CDS":
                    continue
                gene_id = attrs.get("gene_id") or attrs.get("transcript_id") or f"{seq}:{start}"
                tx = (seq, gene_id, attrs.get("transcript_id", gene_id))
                cds_by_tx[tx].append((start, end, int(phase) if phase.isdigit() else 0, strand))
                tx_info.setdefault(tx, {"gene": gene_id, "label": attrs.get("gene_name") or gene_id,
                                        "product": attrs.get("product", "")})
                continue
            fid = attrs.get("ID")
            parent = attrs.get("Parent", "").split(",")[0] or None
            if ftype == "CDS":
                key = parent or fid or f"{seq}:{start}"
                cds_by_tx[(seq, key)].append((start, end, int(phase) if phase.isdigit() else 0, strand))
                if attrs.get("product") and (seq, key) not in tx_info:
                    tx_info[(seq, key)] = {"product": attrs["product"]}
            elif fid:
                features[fid] = {"type": ftype, "parent": parent, "attrs": attrs}

    genes: dict[tuple, Gene] = {}
    for tx, parts in cds_by_tx.items():
        seq = tx[0]
        info = tx_info.get(tx, {})
        if is_gtf:
            gene_key, original = info["gene"], info["gene"]
            label_src = info["label"]
        else:
            key = tx[1]
            node = features.get(key)
            gene_key = key
            # walk up to the gene (top-level feature)
            seen = set()
            while node and node.get("parent") and node["parent"] in features and node["parent"] not in seen:
                seen.add(gene_key)
                gene_key = node["parent"]
                node = features[gene_key]
            attrs = node["attrs"] if node else {}
            original = gene_key
            label_src = attrs.get("locus_tag") or attrs.get("gene_id") or gene_key or attrs.get("Name")
            if not info.get("product"):
                info = {**info, "product": features.get(key, {}).get("attrs", {}).get("product", "")}
        parts = sorted(set(parts))
        strand = parts[0][3]
        cds = [(s, e, p) for s, e, p, _ in parts]
        length = sum(e - s + 1 for s, e, _ in cds)
        old = genes.get((seq, gene_key))
        if old and sum(e - s + 1 for s, e, _ in old.cds) >= length:
            continue
        genes[(seq, gene_key)] = Gene(label=_clean_label(str(label_src)), original_id=str(original), seq=seq,
                                      strand=strand, start=cds[0][0], end=max(e for _, e, _ in cds), cds=cds,
                                      product=info.get("product", ""))

    by_seq: dict[str, list[Gene]] = defaultdict(list)
    for gene in genes.values():
        by_seq[gene.seq].append(gene)
    for seq_genes in by_seq.values():
        seq_genes.sort(key=lambda g: (g.start, g.end, g.label))
        used: dict[str, int] = {}
        for gene in seq_genes:                 # unique labels per contig
            n = used.get(gene.label, 0)
            used[gene.label] = n + 1
            if n:
                gene.label = f"{gene.label}_{n + 1}"
    return dict(by_seq)


# ==== 3. Cache: parse each annotation file once ======================================================

class AnnotationStore:
    """Gene models of the assemblies that have an annotation, parsed once into ``cache_dir`` and loaded
    one assembly at a time."""

    def __init__(self, mapping: dict[str, str], cache_dir: str, translation_table: int = 1):
        self.mapping = mapping
        self.cache_dir = cache_dir
        self.translation_table = int(translation_table)
        self._loaded: tuple[str, dict] | None = None

    def __contains__(self, accession: str) -> bool:
        return accession in self.mapping

    def _cache_file(self, accession: str) -> str:
        path = self.mapping[accession]
        tag = hashlib.md5(f"{CACHE_VERSION}:{os.path.abspath(path)}:{os.path.getsize(path)}:"
                          f"{os.path.getmtime(path)}".encode()).hexdigest()[:10]
        return os.path.join(self.cache_dir, f"{accession}.{tag}.pickle")

    def genes(self, accession: str) -> dict[str, list[Gene]]:
        if self._loaded and self._loaded[0] == accession:
            return self._loaded[1]
        cache = self._cache_file(accession)
        if os.path.exists(cache):
            with open(cache, "rb") as fh:
                data = pickle.load(fh)
        else:
            data = parse_annotation(self.mapping[accession])
            n = sum(len(v) for v in data.values())
            log.info("Annotation of %s: %d genes on %d contigs (%s)", accession, n, len(data),
                     os.path.basename(self.mapping[accession]))
            if n == 0:
                log.warning("Annotation of %s has no CDS features: %s", accession, self.mapping[accession])
            os.makedirs(self.cache_dir, exist_ok=True)
            for old in glob.glob(os.path.join(glob.escape(self.cache_dir), f"{accession}.*.pickle")):
                os.remove(old)
            tmp = f"{cache}.part"
            with open(tmp, "wb") as fh:
                pickle.dump(data, fh)
            os.replace(tmp, cache)
        self._loaded = (accession, data)
        return data


# ==== 4. Write the annotation of one extracted region ================================================

def _to_region(start: int, end: int, win_start: int, win_end: int, reverse: bool) -> tuple[int, int]:
    if reverse:
        return win_end - end + 1, win_end - start + 1
    return start - win_start + 1, end - win_start + 1


def region_genes(genes: list[Gene], win_start: int, win_end: int) -> list[Gene]:
    """Genes whose whole CDS lies in [win_start, win_end] (1-based, inclusive)."""
    return [g for g in genes if g.cds[0][0] >= win_start and max(e for _, e, _ in g.cds) <= win_end]


def coding_sequence(region_seq: str, gene: Gene, win_start: int, win_end: int, reverse: bool) -> str:
    """CDS of ``gene`` (5'->3') cut from the extracted region sequence."""
    strand = gene.strand
    if reverse:
        strand = "-" if strand == "+" else "+"
    parts = []
    for s, e, _ in gene.cds:
        rs, re_ = _to_region(s, e, win_start, win_end, reverse)
        parts.append((rs, re_))
    parts.sort()
    seq = "".join(region_seq[s - 1:e] for s, e in parts)
    if strand == "-":
        seq = str(Seq(seq).reverse_complement())
    # phase of the first CDS part (5' end): bases to skip before the first codon
    first = gene.cds[0] if gene.strand == "+" else gene.cds[-1]
    return seq[first[2]:]


def translate(cds: str, table: int = 1) -> str:
    cds = cds[: len(cds) - len(cds) % 3]
    protein = str(Seq(cds).translate(table=table))
    return protein[:-1] if protein.endswith("*") else protein


def write_region_gff3(gff3_path: str, seq_name: str, region_seq: str, genes: list[Gene], win_start: int,
                      win_end: int, reverse: bool, table: int = 1) -> int:
    """Write the genes in AUGUSTUS-like GFF3 for one extracted region. Returns the number of genes."""
    rows = []
    for gene in genes:
        strand = gene.strand if not reverse else ("-" if gene.strand == "+" else "+")
        cds_parts = sorted((*_to_region(s, e, win_start, win_end, reverse), p) for s, e, p in gene.cds)
        g_start, g_end = cds_parts[0][0], max(e for _, e, _ in cds_parts)
        protein = translate(coding_sequence(region_seq, gene, win_start, win_end, reverse), table)
        rows.append((g_start, g_end, gene, strand, cds_parts, protein))
    rows.sort(key=lambda r: (r[0], r[1]))
    with open(gff3_path, "w", encoding="utf-8", newline="") as out:
        out.write("##gff-version 3\n")
        out.write("# genes from the assembly's own annotation (balsel assembly_annotation)\n")
        for g_start, g_end, gene, strand, cds_parts, protein in rows:
            label = gene.label
            extra = f";original_id={_attr(gene.original_id)}"
            if gene.product:
                extra += f";product={_attr(gene.product)}"
            out.write(f"# start gene {label}\n")
            out.write(f"{seq_name}\tassembly_annotation\tgene\t{g_start}\t{g_end}\t.\t{strand}\t.\t"
                      f"ID={label}{extra}\n")
            out.write(f"{seq_name}\tassembly_annotation\tmRNA\t{g_start}\t{g_end}\t.\t{strand}\t.\t"
                      f"ID={label}.t1;Parent={label}\n")
            for s, e, p in cds_parts:
                out.write(f"{seq_name}\tassembly_annotation\tCDS\t{s}\t{e}\t.\t{strand}\t{p}\t"
                          f"ID={label}.t1.cds;Parent={label}.t1\n")
            out.write(f"# protein sequence = [{protein}]\n")
            out.write(f"# end gene {label}\n")
    return len(rows)


def _attr(text: str) -> str:
    return text.replace("%", "%25").replace(";", "%3B").replace("=", "%3D").replace(",", "%2C") \
        .replace("&", "%26").replace("\t", " ")


def annotate_extracted(store: AnnotationStore, accession: str, contig: str, fasta_path: str, seq_name: str,
                       region_seq: str, win_start: int, win_end: int, reverse: bool) -> int:
    """Write ``<fasta without .fa>.gff3`` from the assembly's annotation; returns the number of genes
    (0: nothing written, the region is left to AUGUSTUS)."""
    genes = region_genes(store.genes(accession).get(contig, []), win_start, win_end)
    if not genes:
        return 0
    gff3_path = os.path.splitext(fasta_path)[0] + ".gff3"
    return write_region_gff3(gff3_path, seq_name, region_seq, genes, win_start, win_end, reverse,
                             store.translation_table)


def record_source(sequence_dir: str, region: str, accession: str, label: str, source: str, genes: int) -> None:
    path = os.path.join(sequence_dir, SOURCES_TABLE)
    new = not os.path.exists(path)
    with open(path, "a", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        if new:
            writer.writerow(["region", "assembly", "allele_group", "annotation", "genes"])
        writer.writerow([region, accession, label, source, genes])


def check_contigs(store: AnnotationStore, assembly_fasta: dict[str, str], prefix_of) -> None:
    """Stop when an annotation names none of its assembly's contigs (e.g. "chr1" against "CP0123.1")."""
    from .download import fasta_ids
    for acc in sorted(store.mapping):
        fasta = assembly_fasta.get(acc)
        if not fasta:
            continue
        prefix = prefix_of(fasta)
        contigs = {c[len(prefix):] if prefix and c.startswith(prefix) else c for c in fasta_ids(fasta)}
        annotated = set(store.genes(acc))
        if annotated and not annotated & contigs:
            raise ValueError(f"assembly_annotation: the annotation of {acc} ({store.mapping[acc]}) names none "
                             f"of the assembly's contigs (annotation: {', '.join(sorted(annotated)[:3])}; "
                             f"assembly: {', '.join(sorted(contigs)[:3])})")
        missing = annotated - contigs
        if missing:
            log.warning("assembly_annotation: %d contigs of the annotation of %s are not in the assembly "
                        "(e.g. %s)", len(missing), acc, sorted(missing)[0])
