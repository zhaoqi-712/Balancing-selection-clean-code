"""Tests for the protein extraction fixes P2-07 and P2-08 (see docs/phase2_test_run/bug_log.md)."""
import os

from Bio import SeqIO

from load_clinker_csv import extract_aminoacid

GFF3 = """\
# start gene g1
chr1\tAUGUSTUS\tgene\t1\t300\t1\t+\t.\tID=g1;
# protein sequence = [MSTKLVA]
# Evidence for and against this transcript:
# % of transcript supported by hints (any source): 0
# CDS exons: 0/2
# end gene g1
# start gene g2
chr1\tAUGUSTUS\tgene\t400\t900\t1\t+\t.\tID=g2;
# protein sequence = [MAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA
# CCCCCCCCCC
# DDDDD]
# Evidence for and against this transcript:
# end gene g2
"""


def _run(tmp_path, genes):
    ann_dir = tmp_path / "region"
    ann_dir.mkdir()
    (ann_dir / "reg__GCA_1.1__chr1__1-1000__diver_allele.gff3").write_text(GFF3)
    out = tmp_path / "out.fasta"
    info = {"genomic_region": "reg", "assembly_ID": "GCA_1.1",
            "assembly_label": "diver_allele", "included_genes": genes}
    extract_aminoacid(str(ann_dir), info, str(out))
    if not out.exists():
        return {}
    return {r.id: str(r.seq) for r in SeqIO.parse(str(out), "fasta")}


def test_single_line_protein_has_no_comment_text(tmp_path):
    seqs = _run(tmp_path, ["g1.t1.cds"])
    assert seqs == {"reg__GCA_1.1__diver_allele__g1": "MSTKLVA"}


def test_multi_line_protein_unchanged(tmp_path):
    seqs = _run(tmp_path, ["g2.t1.cds"])
    assert seqs["reg__GCA_1.1__diver_allele__g2"] == "M" + "A" * 76 + "C" * 10 + "D" * 5


def test_no_gene_placeholder_writes_no_empty_record(tmp_path):
    seqs = _run(tmp_path, ["no_gene", "g1.t1.cds"])
    assert list(seqs) == ["reg__GCA_1.1__diver_allele__g1"]
    assert all(seqs.values())
