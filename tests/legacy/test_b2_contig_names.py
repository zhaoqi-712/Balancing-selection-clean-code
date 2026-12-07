"""B2: contig names that contain "_" must survive from the BAM to sequence extraction.

The original code (commit f7ffb5a) kept only the last "_" field of the read name as the contig name
("scaffold_1" -> "1") and then looked the contig up with a substring test ("1" in record.id), so it
could extract the wrong contig. See docs/phase2_test_run/bug_log.md.
"""
import os

import pysam
from Bio import SeqIO

from analyze_position import extract_align_seq
from make_outputs import extract_allele_sequence, sequence_label

ACC = "GCA_000001.1"
FILE_NAME = f"{ACC}_{ACC}_ASM1v1_genomic.fna"
PREFIX = FILE_NAME[: -len("genomic.fna")]  # header prefix written by process_fna_file()

# scaffold_12 comes first so that a substring lookup for "1" hits the wrong contig.
CONTIGS = {
    "scaffold_12": "C" * 3000,
    "scaffold_1": "A" * 3000,
}


def write_assembly(tmp_path):
    path = tmp_path / FILE_NAME
    with open(path, "w") as f:
        for name, seq in CONTIGS.items():
            f.write(f">{PREFIX}{name} test contig\n{seq}\n")
    return str(path)


def write_bam(tmp_path):
    """Each contig aligns to chr1:1000-2000 with a 1000M CIGAR."""
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 5000}]}
    unsorted = str(tmp_path / "unsorted.bam")
    with pysam.AlignmentFile(unsorted, "wb", header=header) as bam:
        for name, seq in CONTIGS.items():
            read = pysam.AlignedSegment()
            read.query_name = f"{PREFIX}{name}"
            read.query_sequence = seq[:1000]
            read.flag = 0
            read.reference_id = 0
            read.reference_start = 1000
            read.mapping_quality = 60
            read.cigartuples = [(0, 1000)]
            bam.write(read)
    sorted_bam = str(tmp_path / "test.sorted.bam")
    pysam.sort("-o", sorted_bam, unsorted)
    pysam.index(sorted_bam)
    return sorted_bam


def test_full_contig_name_is_kept(tmp_path):
    bam = write_bam(tmp_path)
    info = extract_align_seq(bam, "chr1", 1100, 1900)
    names = sorted(d["seq_ID"] for d in info["seq_info"])
    assert names == sorted(f"{PREFIX}{n}" for n in CONTIGS)
    assert {d["Genome_accession"] for d in info["seq_info"]} == {ACC}


def test_sequence_label_strips_file_prefix():
    path = f"/data/{FILE_NAME}"
    assert sequence_label(f"{PREFIX}scaffold_12", path) == "scaffold_12"
    assert sequence_label(f"{PREFIX}NW_012345.1", path) == "NW_012345.1"
    # Reference sequences are not renamed, so they come back unchanged.
    assert sequence_label("NC_007194.1", "/ref/GCF_000002655.1_genomic.fna") == "NC_007194.1"


def test_extraction_picks_the_right_contig(tmp_path):
    assembly = write_assembly(tmp_path)
    out = str(tmp_path / "out.fa")
    extract_allele_sequence(assembly, ACC, "g1.t1", f"{PREFIX}scaffold_1", 1, 10, "forward", out)
    record = next(SeqIO.parse(out, "fasta"))
    assert str(record.seq) == "A" * 10  # scaffold_1, not scaffold_12
    assert record.id == f"g1.t1__{ACC}__scaffold_1__1-10"
    assert os.path.exists(out)
