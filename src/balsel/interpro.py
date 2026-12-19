"""Idiomorph proteins and their InterPro (Pfam) domains. Ported from legacy ``load_clinker_csv.py``
(with the phase 2 fixes P2-07, P2-08 and P2-09).

For each region, clinker compares the AUGUSTUS genes of the reference region with those of every
extracted assembly. The flank genes that are conserved (identity >= ``high_threshold``) in at least
``ratio_threshold`` of both allele groups serve as anchors; the genes between the anchors in each
assembly are the idiomorph genes. Their proteins are annotated with InterProScan.
"""

from __future__ import annotations

import ast
import glob
import os
import re
from concurrent.futures import ProcessPoolExecutor, as_completed

import pandas as pd

from . import tools
from .log import get_logger

log = get_logger("interpro")


# --- clinker comparison tables ----------------------------------------------------------------------


def load_clinker_table(file_path: str, output_path: str) -> pd.DataFrame:
    """Parse a clinker ``-o`` table into rows, both directions of every comparison, and save them as CSV.

    Args:
        file_path: the clinker table (``<region>_data.txt``).
        output_path: output CSV file.

    Returns:
        The rows as a DataFrame.

    Raises:
        ValueError: a region name is not "<gene>" or "<gene>-<gene>".
    """
    data = []
    current_title = None
    with open(file_path) as fh:
        for line in fh:
            line = line.strip()
            if " vs " in line:
                current_title = line.split("vs")
                query = current_title[0].strip().split("__")
                region_name = query[0]
                region_genes = region_name.split("-")
                if len(region_genes) == 1:
                    upstream_gene = downstream_gene = region_genes[0]
                elif len(region_genes) == 2:
                    upstream_gene, downstream_gene = region_genes
                else:
                    raise ValueError(
                        f"{file_path}: region name '{region_name}' is not '<gene>' or '<gene>-<gene>'"
                    )
                query_genome, query_label = query[1], query[4]
                target = current_title[1].strip().split("__")
                target_genome, target_label = target[1], target[4]
                continue
            if not line or line.startswith("-") or line.startswith("Query"):
                continue
            parts = line.split()
            if len(parts) != 4:
                continue
            q, t, identity, similarity = parts
            common = {
                "Comparison": current_title,
                "Genomic_region": region_name,
                "Upstream_gene": upstream_gene,
                "Downstream_gene": downstream_gene,
            }
            data.append(
                {
                    **common,
                    "Query_genome": query_genome,
                    "Query_label": query_label,
                    "Target_genome": target_genome,
                    "Target_label": target_label,
                    "Query_gene": q,
                    "Target_gene": t,
                    "Identity": float(identity),
                    "Similarity": float(similarity),
                }
            )
            data.append(
                {
                    **common,
                    "Query_genome": target_genome,
                    "Query_label": target_label,
                    "Target_genome": query_genome,
                    "Target_label": query_label,
                    "Query_gene": t,
                    "Target_gene": q,
                    "Identity": float(identity),
                    "Similarity": float(similarity),
                }
            )
    df = pd.DataFrame(data)
    df.to_csv(output_path, index=False)
    return df


def transform_clinker_tables(input_path: str, output_path: str) -> None:
    """Convert every clinker table of a folder with ``load_clinker_table``.

    Args:
        input_path: folder with ``<region>_data.txt`` files.
        output_path: output folder for ``<region>_data_transformed.csv``.
    """
    os.makedirs(output_path, exist_ok=True)
    for name in sorted(os.listdir(input_path)):
        if name.endswith(".txt"):
            load_clinker_table(
                os.path.join(input_path, name), os.path.join(output_path, f"{name[:-4]}_transformed.csv")
            )
    log.info("clinker tables converted, saved to %s", output_path)


# --- anchor genes and idiomorph genes -----------------------------------------------------------------


def count_similar_genes(df: pd.DataFrame, query_gene: str, threshold: float) -> dict:
    """For each assembly: its best hit to a reference gene, when that hit has identity >= ``threshold``.

    The gene name must equal the one in the table (the thesis code matched it as a substring / regular
    expression, so e.g. "g1.t1" also matched "g1xt1").

    Args:
        df: clinker rows of the reference against one allele group.
        query_gene: the reference gene, e.g. "g12.t1.cds".
        threshold: minimum identity.

    Returns:
        {assembly: best matching gene}.
    """
    df_gene = df[df["Query_gene"] == query_gene]
    similar = {}
    for assembly in df_gene["Target_genome"].unique().tolist():
        df_target = df_gene[df_gene["Target_genome"] == assembly]
        best = df_target.loc[df_target["Identity"].idxmax()]
        if best["Identity"] >= threshold:
            similar[assembly] = best["Target_gene"]
    return similar


_GENE_NUMBER = re.compile(r"^(\D*)(\d+)(.*)$")


def gene_order_key(gene: str) -> tuple:
    """Sort key that follows the AUGUSTUS gene numbers: g998.t1 < g999.t1 < g1000.t1.

    AUGUSTUS numbers the genes of a sequence in reference order, so this is the order along the reference.
    Names without a number sort after the numbered ones, as text.

    Args:
        gene: the gene name.
    """
    match = _GENE_NUMBER.match(gene)
    if not match:
        return (1, gene, 0, "")
    prefix, number, rest = match.groups()
    return (0, prefix, int(number), rest)


def gene_base(gene: str) -> str:
    """Gene name without transcript and CDS suffixes: "g12.t1.cds" -> "g12".

    Args:
        gene: the gene name.
    """
    return gene.split(".")[0]


def search_anchor_gene(
    query_gene: str,
    df_ref: pd.DataFrame,
    df_diver: pd.DataFrame,
    orientation: str,
    ratio_threshold: float,
    high_threshold: float,
    basic_threshold: float,
    max_tries: int = 4,
    include_query: bool = False,
):
    """Walk outwards from a region's first (upstream) or last (downstream) gene to the first conserved gene.

    A gene is conserved when at least ``ratio_threshold`` of both groups have a hit with identity >=
    ``high_threshold``. Genes are ordered by their AUGUSTUS number (``gene_order_key``).

    Args:
        query_gene: the region's first gene (upstream) or last gene (downstream), e.g. "g12".
        df_ref: clinker rows of the reference against the reference-group assemblies.
        df_diver: clinker rows of the reference against the divergent-group assemblies.
        orientation: "upstream" or "downstream".
        ratio_threshold: fraction of each group that must carry the gene (``interpro.ratio_threshold``).
        high_threshold: identity that counts as conserved (``interpro.high_threshold``).
        basic_threshold: identity for the matching genes returned (``interpro.basic_threshold``).
        max_tries: largest number of genes tried.
        include_query: try the region's own gene first. Used for insertion sites between genes, where the
            region is named after the two neighbouring (flank) genes, so that they can be the anchors and only
            the inserted genes lie between them.

    Returns:
        (matching gene per reference-group assembly, the same for the divergent group, number of genes tried),
        or None when no gene within ``max_tries`` is conserved, or the region's gene is not in the table.
    """
    local_genes = df_ref["Query_gene"].unique().tolist()
    genes_sorted = sorted(local_genes, key=gene_order_key, reverse=(orientation == "upstream"))
    # The region's own gene, matched by its full base name (the thesis code took the first gene that
    # contained the name as a substring, so "g12" also matched "g120.t1", and sorted the genes as text,
    # so g1000 came before g998).
    start = next((i for i, gene in enumerate(genes_sorted) if gene_base(gene) == gene_base(query_gene)), None)
    if start is None:
        log.warning("Gene %s is not in the clinker table of the reference region", query_gene)
        return None
    candidates = genes_sorted[start:] if include_query else genes_sorted[start + 1 :]

    n_ref = len(df_ref["Target_genome"].unique())
    n_diver = len(df_diver["Target_genome"].unique())
    if n_ref * n_diver == 0:
        return None

    for tries, gene in enumerate(candidates[:max_tries], start=1):
        ref_ratio = len(count_similar_genes(df_ref, gene, high_threshold)) / n_ref
        diver_ratio = len(count_similar_genes(df_diver, gene, high_threshold)) / n_diver
        if ref_ratio >= ratio_threshold and diver_ratio >= ratio_threshold:
            return (
                count_similar_genes(df_ref, gene, basic_threshold),
                count_similar_genes(df_diver, gene, basic_threshold),
                tries,
            )
    return None


def genes_between(df: pd.DataFrame, assembly: str, up_gene: str, down_gene: str) -> list[str]:
    """Genes of an assembly between its two anchor genes, in order of first appearance in the clinker table.

    Args:
        df: clinker rows of the reference against the assembly's group.
        assembly: the assembly.
        up_gene: the assembly's upstream anchor gene.
        down_gene: the assembly's downstream anchor gene.

    Returns:
        The genes, or ["no_gene"] when there are none.
    """
    genes = df[df["Target_genome"] == assembly]["Target_gene"].unique().tolist()
    start_pos = end_pos = None
    for i, gene in enumerate(genes):
        if gene == up_gene:
            start_pos = i + 1
        if gene == down_gene:
            end_pos = i
    if start_pos is not None and end_pos is not None and start_pos < end_pos:
        return genes[start_pos:end_pos]
    return ["no_gene"]


class AnchorNotFound(Exception):
    """No conserved anchor gene on one or both sides of a region; ``record`` is the row for the table of
    regions without anchor (genomic_region, failed_side, genes_tried_per_side).
    """

    def __init__(self, record: dict):
        """Keep the row for the table of regions without anchor.

        Args:
            record: dict with genomic_region, failed_side and genes_tried_per_side.
        """
        super().__init__(f"{record['genomic_region']}: no conserved anchor gene {record['failed_side']}")
        self.record = record


def idiomorph_genes(
    region: str,
    upstream_gene: str,
    downstream_gene: str,
    df_ref: pd.DataFrame,
    df_diver: pd.DataFrame,
    settings: dict,
    anchor_at_region_genes: bool = False,
) -> list[dict]:
    """The genes of every assembly between the region's conserved anchor genes.

    Args:
        region: the region name.
        upstream_gene: the region's first gene, e.g. "g12".
        downstream_gene: the region's last gene.
        df_ref: clinker rows of the reference against the reference-group assemblies.
        df_diver: clinker rows of the reference against the divergent-group assemblies.
        settings: the ``interpro`` settings (thresholds and max_reference_gene_tries).
        anchor_at_region_genes: the region's own genes may be the anchors (insertion sites between genes).

    Returns:
        One dict per assembly with genomic_region, assembly_ID, assembly_label, ref_included and
        included_genes.

    Raises:
        AnchorNotFound: no anchor gene on one or both sides.
    """
    max_tries = int(settings["max_reference_gene_tries"])
    hits = {}
    for side, gene in (("upstream", upstream_gene), ("downstream", downstream_gene)):
        hit = search_anchor_gene(
            gene,
            df_ref,
            df_diver,
            side,
            settings["ratio_threshold"],
            settings["high_threshold"],
            settings["basic_threshold"],
            max_tries,
            include_query=anchor_at_region_genes,
        )
        hits[side] = hit if hit is not None and hit[0] and hit[1] else None
    failed = " and ".join(side for side, hit in hits.items() if hit is None)
    if failed:
        log.warning(
            "%s: no conserved anchor gene %s (up to %d genes tried per side)", region, failed, max_tries
        )
        raise AnchorNotFound(
            {"genomic_region": region, "failed_side": failed, "genes_tried_per_side": max_tries}
        )
    (up_ref, up_diver, up_rank), (down_ref, down_diver, down_rank) = hits["upstream"], hits["downstream"]
    info = []
    for label, ups, downs, df in (
        ("ref_allele", up_ref, down_ref, df_ref),
        ("diver_allele", up_diver, down_diver, df_diver),
    ):
        for assembly, up_gene in ups.items():
            if assembly not in downs:
                continue
            info.append(
                {
                    "genomic_region": region,
                    "assembly_ID": assembly,
                    "assembly_label": label,
                    "ref_included": f"up {up_rank - 1}, down {down_rank - 1}",
                    "included_genes": genes_between(df, assembly, up_gene, downs[assembly]),
                }
            )
    return info


# --- proteins -----------------------------------------------------------------------------------------


def find_file(folder: str, accession: str, suffix: str):
    """The file ``*__<accession>__*<suffix>`` in a folder (the first one if there are several).

    Args:
        folder: the folder.
        accession: assembly accession, the second "__"-separated part of the file name.
        suffix: end of the file name, e.g. ".gff3".

    Returns:
        The path, or None when no file matches.
    """
    matches = sorted(glob.glob(os.path.join(glob.escape(folder), f"*__{glob.escape(accession)}__*{suffix}")))
    if not matches:
        log.warning("No %s file found for %s in %s", suffix, accession, folder)
        return None
    if len(matches) > 1:
        log.warning("Several %s files for %s, using %s", suffix, accession, os.path.basename(matches[0]))
    return matches[0]


def protein_from_augustus(gff_path: str, gene: str) -> str:
    """Protein sequence of a gene from the comment lines of an AUGUSTUS GFF3 file.

    Args:
        gff_path: the AUGUSTUS GFF3 file.
        gene: gene ID, e.g. "g3".

    Returns:
        The sequence, or "" when the file has none for the gene.
    """
    start_header, end_header = f"start gene {gene}", f"end gene {gene}"
    in_gene = in_seq = False
    seq_lines: list[str] = []
    with open(gff_path, encoding="utf-8-sig") as fh:
        for line in fh:
            line = line.strip()
            if not line.startswith("#"):
                continue
            if start_header in line:
                in_gene = True
                continue
            if end_header in line:
                break
            if not in_gene:
                continue
            line = line.lstrip("# ").strip()
            if line.startswith("protein sequence = ["):
                first = line.split("[", 1)[1]
                # P2-07 fix: a protein on one line ends with "]" on that line
                if first.endswith("]"):
                    seq_lines.append(first.rstrip("]"))
                    in_seq = False
                else:
                    seq_lines.append(first)
                    in_seq = True
            elif in_seq:
                if line.endswith("]"):
                    seq_lines.append(line.rstrip("]"))
                    in_seq = False
                else:
                    seq_lines.append(line)
    return "".join(seq_lines).replace(" ", "").replace("\n", "")


def write_proteins(annotation_dir: str, gene_info: dict, output_file: str) -> bool:
    """Append the protein sequences of an assembly's idiomorph genes to a FASTA file.

    Genes without a protein (and the "no_gene" placeholder) are skipped (P2-08 fix).

    Args:
        annotation_dir: region folder with the AUGUSTUS GFF3 files of the assemblies.
        gene_info: one entry of ``idiomorph_genes``.
        output_file: FASTA file to append to.

    Returns:
        False when the assembly's GFF3 file is missing, else True.
    """
    region = gene_info["genomic_region"]
    accession = gene_info["assembly_ID"]
    label = gene_info["assembly_label"]
    genes = [g.split(".")[0] for g in gene_info["included_genes"]]
    gff_path = find_file(annotation_dir, accession, ".gff3")
    if not gff_path:
        return False
    for gene in genes:
        protein = protein_from_augustus(gff_path, gene)
        if not protein:
            # P2-08 fix: no empty records ("no_gene" placeholder or gene without protein)
            log.info(
                "No protein sequence for %s %s %s %s, record not written", region, accession, label, gene
            )
            continue
        with open(output_file, "a", encoding="utf-8") as out:
            out.write(f">{region}__{accession}__{label}__{gene}\n")
            for i in range(0, len(protein), 60):
                out.write(protein[i : i + 60] + "\n")
    return True


def region_proteins(
    table_csv: str,
    annotation_dir: str,
    protein_fasta: str,
    settings: dict,
    anchor_at_region_genes: bool = False,
) -> list[dict]:
    """Idiomorph genes and proteins of one region, from its transformed clinker table.

    Args:
        table_csv: the region's ``<region>_data_transformed.csv``.
        annotation_dir: region folder with the AUGUSTUS GFF3 files.
        protein_fasta: output FASTA of the proteins (replaced).
        settings: the ``interpro`` settings.
        anchor_at_region_genes: the region's own genes may be the anchors.

    Returns:
        The entries of ``idiomorph_genes``.

    Raises:
        AnchorNotFound: no anchor gene on one or both sides.
    """
    df = pd.read_csv(table_csv)
    region = df.loc[0, "Genomic_region"]
    upstream_gene = df.loc[0, "Upstream_gene"].split(".")[0]
    downstream_gene = df.loc[0, "Downstream_gene"].split(".")[0]
    df_ref_data = df[
        (df["Query_label"] == "ref_AUGUSTUS") & (df["Target_label"].isin(["ref_allele", "diver_allele"]))
    ]
    df_ref = df_ref_data[df_ref_data["Target_label"] == "ref_allele"]
    df_diver = df_ref_data[df_ref_data["Target_label"] == "diver_allele"]
    info = idiomorph_genes(
        region, upstream_gene, downstream_gene, df_ref, df_diver, settings, anchor_at_region_genes
    )
    if os.path.exists(protein_fasta):
        os.remove(protein_fasta)
    for gene_info in info:
        write_proteins(annotation_dir, gene_info, protein_fasta)
    log.info("Protein sequences of %s saved to %s", region, protein_fasta)
    return info


def all_region_proteins(
    transformed_path: str,
    sequence_path: str,
    protein_path: str,
    settings: dict,
    anchor_at_region_genes: set[str] | frozenset[str] = frozenset(),
) -> tuple[dict, list[dict]]:
    """``region_proteins`` for every region; regions without anchor genes are skipped and recorded.

    Args:
        transformed_path: folder of the transformed clinker tables.
        sequence_path: folder of the extracted sequences, one subfolder per region.
        protein_path: output folder for ``<region>_protein.fasta``.
        settings: the ``interpro`` settings.
        anchor_at_region_genes: names of the regions whose own genes may be the anchors.

    Returns:
        ({region: {assembly: idiomorph entry}}, [row per region without anchor]).
    """
    os.makedirs(protein_path, exist_ok=True)
    candidate_info, failures = [], []
    for name in sorted(os.listdir(transformed_path)):
        region = name.split("_")[0]
        try:
            info = region_proteins(
                f"{transformed_path}/{region}_data_transformed.csv",
                f"{sequence_path}/{region}",
                f"{protein_path}/{region}_protein.fasta",
                settings,
                region in anchor_at_region_genes,
            )
        except AnchorNotFound as err:
            log.warning("%s: no anchor genes in the clinker data, skipped", region)
            failures.append(err.record)
            continue
        candidate_info.extend(info)
    result: dict = {}
    for info in candidate_info:
        result.setdefault(info["genomic_region"], {})[info["assembly_ID"]] = info
    return result, failures


# --- InterProScan ---------------------------------------------------------------------------------------


def interproscan(
    fasta: str, output_base: str, applications: list[str], workdir: str, extra_args: list[str] | None = None
) -> str:
    """Run InterProScan on one protein FASTA; an existing result is kept.

    ``-f tsv -t p -i -appl -b`` are fixed because the rest of the pipeline reads protein TSV output. A failed
    run is logged, not raised.

    Args:
        fasta: protein FASTA.
        output_base: output path without extension (``-b``); the result is ``<output_base>.tsv``.
        applications: InterPro member databases, e.g. ["Pfam"].
        workdir: working directory (InterProScan writes its temp/ folder there).
        extra_args: extra options (``interpro.extra_args``, default ``--goterms``), added after the input file.

    Returns:
        The path of the result.
    """
    final = f"{output_base}.tsv"
    if os.path.exists(final):
        log.info("InterProScan result exists, skipped: %s", final)
        return final
    cmd = [
        "interproscan.sh",
        "-f",
        "tsv",
        "-t",
        "p",
        "-i",
        fasta,
        *(extra_args or []),
        "-appl",
        ",".join(applications),
        "-b",
        output_base,
    ]
    # cwd: InterProScan writes its temp/ folder into the working directory
    done = tools.run(cmd, check=False, cwd=workdir)
    if done.returncode != 0:
        log.warning("InterProScan failed (exit status %d) for %s", done.returncode, fasta)
    return final


def run_interproscan_all(
    protein_path: str,
    annotation_path: str,
    applications: list[str],
    workers: int,
    extra_args: list[str] | None = None,
) -> None:
    """Run InterProScan on every protein FASTA of a folder, ``workers`` at a time.

    Args:
        protein_path: folder with ``*.fasta`` files.
        annotation_path: output folder.
        applications: InterPro member databases.
        workers: InterProScan runs at the same time.
        extra_args: extra InterProScan options.
    """
    tools.require("interproscan.sh")
    os.makedirs(annotation_path, exist_ok=True)
    fastas = sorted(f for f in os.listdir(protein_path) if f.endswith(".fasta"))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        futures = [
            pool.submit(
                interproscan,
                os.path.join(protein_path, f),
                os.path.join(annotation_path, f[: -len(".fasta")]),
                applications,
                annotation_path,
                extra_args,
            )
            for f in fastas
        ]
        for fut in as_completed(futures):
            log.info("[InterPro Done] %s", fut.result())


def load_interpro(tsv: str) -> list[dict]:
    """Pfam rows of an InterProScan TSV, ordered by protein and domain position.

    InterProScan writes rows in a different order on every run (it is multi-threaded); the order by position
    (N- to C-terminal) makes the annotation table stable.

    Args:
        tsv: the InterProScan result.
    """
    columns = [
        "seq_id",
        "md5",
        "length",
        "source",
        "domain_info",
        "domain_name",
        "start",
        "end",
        "evalue",
        "status",
        "date",
        "ipr_accession",
        "ipr_name",
        "go_terms",
        "extra",
    ]
    rows = []
    with open(tsv, encoding="utf-8-sig") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            row = dict(zip(columns, line.split("\t"), strict=False))  # "extra" may be missing
            row["go_terms"] = [t.strip("|") for t in row["go_terms"].split("(InterPro)") if t.strip("|")]
            if row["source"] != "Pfam":
                continue
            rows.append(row)
    # InterProScan writes rows in a different order on every run (it is multi-threaded). Order the
    # domains of each protein by position (N- to C-terminal) so that the annotation table is stable.
    rows.sort(key=_domain_order)
    return rows


def _domain_order(row: dict):
    """Sort key of a domain row: protein, start, end, then the domain names.

    Args:
        row: one row of ``load_interpro``.
    """

    def as_int(value):
        """The value as int, 0 when it is not a number.

        Args:
            value: the value.
        """
        try:
            return int(value)
        except (TypeError, ValueError):
            return 0

    return (row["seq_id"], as_int(row["start"]), as_int(row["end"]), row["domain_info"], row["domain_name"])


def interpro_by_gene(rows: list[dict]) -> dict:
    """Domains, InterPro entries and GO terms per assembly and gene; "-" becomes "unpredicted".

    Args:
        rows: rows of ``load_interpro``.

    Returns:
        {assembly: {gene: {"domain_name": [...], "ipr_name": [...], "go_terms": [...]}}}.
    """
    result: dict = {}
    for row in rows:
        parts = row["seq_id"].split("__")
        assembly, gene = parts[1], parts[3]
        entry = result.setdefault(assembly, {}).setdefault(
            gene, {"domain_name": [], "ipr_name": [], "go_terms": []}
        )
        entry["domain_name"].append("unpredicted" if row["domain_name"] == "-" else row["domain_name"])
        entry["ipr_name"].append("unpredicted" if row["ipr_name"] == "-" else row["ipr_name"])
        entry["go_terms"].append("unpredicted" if row["go_terms"] == "-" else row["go_terms"])
    return result


def pipe_join(items) -> str:
    """Join items with " | " ("" for no items).

    Args:
        items: the items.
    """
    return "" if len(items) == 0 else " | ".join(str(i) for i in items)


def annotate_genes(assembly: str, genes: list[str], by_gene: dict):
    """Domains, InterPro entries and GO terms of the genes of one assembly ("unpredicted" for a gene without).

    Args:
        assembly: the assembly.
        genes: its idiomorph genes.
        by_gene: output of ``interpro_by_gene``.

    Returns:
        (domains, InterPro entries, GO terms), one entry per gene.
    """
    domains, iprs, gos = [], [], []
    for gene in genes:
        gene_id = gene.split(".")[0]
        if gene_id not in by_gene[assembly]:
            domains.append("unpredicted")
            gos.append("unpredicted")
            iprs.append("unpredicted")
            continue
        entry = by_gene[assembly][gene_id]
        domains.append(entry["domain_name"])
        iprs.append(entry["ipr_name"])
        gos.append(entry["go_terms"])
    return domains, iprs, gos


def refseq_genes_by_region(final_candidates_xlsx: str) -> dict:
    """RefSeq genes of each region, read from the final candidates table.

    Args:
        final_candidates_xlsx: the table written by ``tables.save_final_candidates``.

    Returns:
        {region: [RefSeq gene, ...]}.
    """
    df = pd.read_excel(final_candidates_xlsx)
    result: dict = {}
    for _, row in df.iterrows():
        region = str(row["genomic_region"]).strip()
        genes = row["RefSeq_genes"]
        if isinstance(genes, str):
            try:
                genes = ast.literal_eval(genes)
            except (ValueError, SyntaxError):
                genes = []
        elif pd.isna(genes):
            genes = []
        result.setdefault(region, []).extend(genes)
    return result


def annotation_table(
    candidate_dict: dict, annotation_path: str, refseq_by_region: dict, output_file: str
) -> None:
    """Write the InterPro annotation table: assemblies with the same genes and domains are one row.

    Args:
        candidate_dict: {region: {assembly: idiomorph entry}} (``all_region_proteins``).
        annotation_path: folder of the InterProScan results.
        refseq_by_region: {region: RefSeq genes} (``refseq_genes_by_region``).
        output_file: output .xlsx file.
    """
    rows = []
    for name in sorted(os.listdir(annotation_path)):
        if not name.endswith(".tsv"):
            continue
        region = name.split("_")[0]
        region_info = candidate_dict[region]
        refseq = pipe_join(refseq_by_region[region])
        data = load_interpro(os.path.join(annotation_path, name))
        if not data:
            rows.append(
                {
                    "genomic_region": region,
                    "RefSeq_genes": refseq,
                    "ref_included": "",
                    "assembly_id": "",
                    "assembly_label": "",
                    "gene": "",
                    "domain_name": "unpredicted",
                    "ipr_name": "unpredicted",
                    "go_terms": "unpredicted",
                }
            )
            continue
        by_gene = interpro_by_gene(data)
        for assembly, info in region_info.items():
            base = {
                "genomic_region": region,
                "RefSeq_genes": refseq,
                "ref_included": info["ref_included"],
                "assembly_id": assembly,
                "assembly_label": info["assembly_label"],
                "gene": pipe_join(info["included_genes"]),
            }
            if assembly not in by_gene:
                rows.append(
                    {
                        **base,
                        "domain_name": "unpredicted",
                        "ipr_name": "unpredicted",
                        "go_terms": "unpredicted",
                    }
                )
                continue
            domains, iprs, gos = annotate_genes(assembly, info["included_genes"], by_gene)
            rows.append(
                {
                    **base,
                    "domain_name": pipe_join(domains),
                    "ipr_name": pipe_join(iprs),
                    "go_terms": pipe_join(gos),
                }
            )
    df = pd.DataFrame(rows)
    # Sort by assembly first so that the assembly_id and gene lists of each group are in a fixed order.
    df = df.sort_values(["genomic_region", "assembly_id"], kind="mergesort").reset_index(drop=True)
    keys = [
        "genomic_region",
        "RefSeq_genes",
        "ref_included",
        "assembly_label",
        "domain_name",
        "ipr_name",
        "go_terms",
    ]
    df2 = df.groupby(keys, dropna=False).agg({"assembly_id": list, "gene": list}).reset_index()
    df2["assembly_number"] = df2["assembly_id"].apply(len)
    df2.to_excel(output_file, index=False)
    log.info("InterPro annotation table saved to %s (%d rows)", output_file, len(df2))
